"""Seed-only benchmark for HMMER versus BLASTP.

This version avoids the Pfam full-family alignment.  It clusters only the
curated seed alignment, assigns whole seed clusters to train/test, and builds
both methods from the same training-side seed sequences.
"""

import argparse
import random
import shutil
import tempfile
from pathlib import Path

import pandas as pd
from Bio import AlignIO
from sklearn.metrics import average_precision_score, roc_auc_score

from benchmark import acc, clean, score_blast, score_hmmer, select_negatives, write_fasta
from benchmark_v3 import cluster_members
from Bio import SeqIO


def require_tools():
    missing = [tool for tool in ("hmmbuild", "hmmsearch", "makeblastdb", "blastp", "mmseqs")
               if shutil.which(tool) is None]
    if missing:
        raise SystemExit("Missing required executable(s): " + ", ".join(missing))


def split_seed_family(fam_dir, args, rng, tmp):
    seed_path = fam_dir / "seed.sto"
    negatives_path = fam_dir / args.negatives_file
    if not seed_path.is_file() or not negatives_path.is_file():
        raise ValueError(f"{fam_dir.name}: missing seed.sto or {args.negatives_file}")

    aln = AlignIO.read(seed_path, "stockholm")
    if not aln:
        raise ValueError(f"{fam_dir.name}: empty seed alignment")

    seed_records = [(r.id, clean(r.seq)) for r in aln]
    seed_fa = tmp / "seed_sequences.fa"
    write_fasta(seed_fa, seed_records)
    cluster_map = cluster_members(seed_fa, tmp, args)

    clusters = {}
    for member, cluster in cluster_map.items():
        clusters.setdefault(cluster, set()).add(member)
    if len(clusters) < 2:
        raise ValueError(f"{fam_dir.name}: seed alignment produced fewer than two clusters")

    cluster_ids = list(clusters)
    rng.shuffle(cluster_ids)
    target_train = max(args.max_size, int(round(args.train_fraction * len(seed_records))))
    train_clusters = set()
    for cluster in cluster_ids:
        train_clusters.add(cluster)
        if sum(len(clusters[c]) for c in train_clusters) >= target_train:
            break
    test_clusters = set(clusters) - train_clusters
    train_ids = set().union(*(clusters[c] for c in train_clusters))
    test_ids = set().union(*(clusters[c] for c in test_clusters))
    if len(train_ids) < args.max_size or not test_ids:
        raise ValueError(f"{fam_dir.name}: seed clusters cannot support requested split")

    train_seqs = {name: seq for name, seq in seed_records if name in train_ids}
    positives = [(name, seq) for name, seq in seed_records if name in test_ids]
    negatives = []
    seen = set()
    for record in SeqIO.parse(negatives_path, "fasta"):
        accession, sequence = acc(record.id), clean(record.seq)
        if (accession, sequence) not in seen:
            seen.add((accession, sequence))
            negatives.append((accession, sequence))
    negatives = select_negatives(
        positives, negatives, args.neg_ratio, rng, match_lengths=True
    )
    if not negatives:
        raise ValueError(f"{fam_dir.name}: no negative sequences selected")

    metadata = {
        "n_pos": len(positives),
        "n_neg": len(negatives),
        "n_seed": len(seed_records),
        "n_train_clusters": len(train_clusters),
        "n_test_clusters": len(test_clusters),
        "n_train_pool": len(train_ids),
        "n_test_pool": len(test_ids),
        "cluster_id": args.cluster_id,
        "cluster_coverage": args.cluster_coverage,
    }
    print(
        f"  seed sequences: {len(seed_records)}; clusters: {len(clusters)} total; "
        f"{len(train_clusters)} train; {len(test_clusters)} test"
    )
    print(f"  positives: {len(positives)}; negatives: {len(negatives)} (length-matched)")
    return aln, train_seqs, positives, negatives, metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", default="data")
    parser.add_argument("--out", default="results/v4")
    parser.add_argument("--sizes", type=int, nargs="+", default=[1, 2, 5, 10, 20, 50])
    parser.add_argument("--reps", type=int, default=20)
    parser.add_argument("--neg-ratio", type=int, default=2)
    parser.add_argument("--negatives-file", default="negatives_v2.fasta")
    parser.add_argument("--cluster-id", type=float, default=0.30)
    parser.add_argument("--cluster-coverage", type=float, default=0.80)
    parser.add_argument("--cluster-threads", type=int, default=4)
    parser.add_argument("--train-fraction", type=float, default=0.80)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    args.max_size = max(args.sizes)
    if args.reps < 1 or args.neg_ratio < 1 or args.cluster_threads < 1:
        parser.error("--reps, --neg-ratio, and --cluster-threads must be positive")
    if any(k < 1 for k in args.sizes):
        parser.error("--sizes values must be positive")
    if not 0 < args.cluster_id <= 1 or not 0 < args.cluster_coverage <= 1:
        parser.error("cluster thresholds must be between 0 and 1")
    if not 0 < args.train_fraction < 1:
        parser.error("--train-fraction must be between 0 and 1")
    require_tools()

    data = Path(args.data)
    families = sorted(
        path for path in data.iterdir()
        if path.is_dir() and (path / "seed.sto").is_file()
        and (path / args.negatives_file).is_file()
    )
    if not families:
        parser.error("no complete seed-only families found")

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)
    rows = []

    for fam_dir in families:
        print(fam_dir.name)
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            aln, train_seqs, positives, negatives, metadata = split_seed_family(
                fam_dir, args, rng, tmp
            )
            test = [(f"t{i}", sequence, 1) for i, (_, sequence) in enumerate(positives)]
            offset = len(test)
            test += [(f"t{offset + i}", sequence, 0) for i, (_, sequence) in enumerate(negatives)]
            test_fa = tmp / "test.fa"
            write_fasta(test_fa, [(name, sequence) for name, sequence, _ in test])
            labels = [name for name, _, _ in test]
            y = [label for _, _, label in test]
            all_ids = sorted(train_seqs)
            for k in args.sizes:
                if k > len(all_ids):
                    continue
                for rep in range(args.reps):
                    chosen = set(rng.sample(all_ids, k))
                    methods = (
                        ("HMMER", lambda: score_hmmer(aln, chosen, test_fa, labels, tmp)),
                        ("BLASTP", lambda: score_blast(train_seqs, chosen, test_fa, labels, tmp)),
                    )
                    for method, fn in methods:
                        scores, build_s, search_s = fn()
                        rows.append({
                            "family": fam_dir.name, "k": k, "rep": rep, "method": method,
                            "roc_auc": roc_auc_score(y, scores),
                            "pr_auc": average_precision_score(y, scores),
                            "build_s": build_s, "search_s": search_s,
                            **metadata,
                        })
                    print(f"  k={k} rep={rep} done")

    if not rows:
        raise SystemExit("No benchmark rows were produced")
    df = pd.DataFrame(rows)
    df["total_s"] = df["build_s"] + df["search_s"]
    df.to_csv(out / "results.csv", index=False)
    summary = df.groupby(["family", "method", "k"])[["roc_auc", "pr_auc", "total_s"]].mean().round(3)
    summary.to_csv(out / "summary.csv")
    print(summary)


if __name__ == "__main__":
    main()
