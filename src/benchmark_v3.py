"""Cluster-based v3 benchmark for HMMER versus BLASTP.

Unlike benchmark.py, this version clusters every full-family sequence with
MMseqs2, keeps whole clusters on one side of the split, and builds both tools
from training sequences drawn from the training-side clusters.

Expected family files:
  seed.sto, full.sto.gz, members.fasta, negatives_v2.fasta

Example:
  python src/benchmark_v3.py --data data --out results/v3 \
      --negatives-file negatives_v2.fasta --neg-ratio 2
"""

import argparse
import gzip
import random
import shutil
import tempfile
from pathlib import Path

import pandas as pd
from Bio import AlignIO, SeqIO
from sklearn.metrics import average_precision_score, roc_auc_score

from benchmark import acc, clean, run, score_blast, score_hmmer, select_negatives, write_fasta


def require_tools():
    missing = [tool for tool in ("hmmbuild", "hmmsearch", "makeblastdb", "blastp", "mmseqs")
               if shutil.which(tool) is None]
    if missing:
        raise SystemExit("Missing required executable(s): " + ", ".join(missing))


def cluster_members(member_fa, tmp, args):
    prefix = tmp / "family_clusters"
    run([
        "mmseqs", "easy-cluster", str(member_fa), str(prefix), str(tmp / "mmseqs_tmp"),
        "--min-seq-id", str(args.cluster_id), "-c", str(args.cluster_coverage),
        "--cov-mode", "0", "--cluster-mode", "0", "--threads", str(args.cluster_threads),
    ])
    cluster_tsv = Path(str(prefix) + "_cluster.tsv")
    if not cluster_tsv.is_file():
        raise RuntimeError(f"MMseqs2 did not create {cluster_tsv}")
    mapping = {}
    for line in cluster_tsv.open():
        representative, member = line.rstrip("\n").split("\t")[:2]
        mapping[member] = representative
    return mapping


def split_family(fam_dir, args, rng, tmp):
    required = [fam_dir / name for name in
                ("seed.sto", "full.sto.gz", "members.fasta", args.negatives_file)]
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise ValueError(f"{fam_dir.name}: missing required file(s): {', '.join(missing)}")

    seed_aln = AlignIO.read(fam_dir / "seed.sto", "stockholm")
    with gzip.open(fam_dir / "full.sto.gz", "rt") as handle:
        full_aln = AlignIO.read(handle, "stockholm")
    records = [(r.id, acc(r.id), clean(r.seq))
               for r in SeqIO.parse(fam_dir / "members.fasta", "fasta")]
    member_ids = {name for name, _, _ in records}
    seed_accessions = {acc(r.id) for r in seed_aln}
    if not member_ids or not full_aln:
        raise ValueError(f"{fam_dir.name}: empty full-family input")
    member_by_accession = {}
    for name, accession, _ in records:
        member_by_accession.setdefault(accession, name)
    missing_seed = seed_accessions - set(member_by_accession)
    if missing_seed:
        raise ValueError(f"{fam_dir.name}: {len(missing_seed)} seed accessions missing from members.fasta")

    cluster_map = cluster_members(fam_dir / "members.fasta", tmp, args)
    if set(cluster_map) != member_ids:
        raise ValueError(f"{fam_dir.name}: MMseqs2 missed {len(member_ids - set(cluster_map))} sequences")

    clusters = {}
    for member, cluster in cluster_map.items():
        clusters.setdefault(cluster, set()).add(member)
    seed_member_ids = {member_by_accession[accession] for accession in seed_accessions}
    seed_clusters = {cluster_map[name] for name in seed_member_ids}
    other_clusters = [cluster for cluster in clusters if cluster not in seed_clusters]
    rng.shuffle(other_clusters)
    train_clusters = set(seed_clusters)
    target_train = max(args.max_size, int(round(args.train_cluster_fraction * len(member_ids))))
    for cluster in other_clusters:
        if sum(len(clusters[c]) for c in train_clusters) >= target_train:
            break
        train_clusters.add(cluster)
    test_clusters = set(clusters) - train_clusters
    train_ids = set().union(*(clusters[c] for c in train_clusters))
    test_ids = set().union(*(clusters[c] for c in test_clusters)) if test_clusters else set()
    if len(train_ids) < args.max_size or not test_ids:
        raise ValueError(f"{fam_dir.name}: cluster split cannot support requested training sizes")

    train_seqs = {r.id: clean(r.seq) for r in full_aln if r.id in train_ids}
    if len(train_seqs) < args.max_size:
        raise ValueError(f"{fam_dir.name}: full alignment lacks enough training sequences")

    positives, seen_acc, seen_seq = [], set(), set()
    for name, accession, sequence in records:
        if name not in test_ids or accession in seen_acc or sequence in seen_seq:
            continue
        seen_acc.add(accession)
        seen_seq.add(sequence)
        positives.append((accession, sequence))
    if not positives:
        raise ValueError(f"{fam_dir.name}: cluster split produced no positive test sequences")
    if len(positives) > args.max_pos:
        rng.shuffle(positives)
        positives = positives[:args.max_pos]

    negatives, negative_seen = [], set()
    for record in SeqIO.parse(fam_dir / args.negatives_file, "fasta"):
        accession, sequence = acc(record.id), clean(record.seq)
        key = (accession, sequence)
        if key not in negative_seen and accession not in seen_acc:
            negative_seen.add(key)
            negatives.append((accession, sequence))
    negatives = select_negatives(positives, negatives, args.neg_ratio, rng, match_lengths=True)
    if not negatives:
        raise ValueError(f"{fam_dir.name}: no negative test sequences selected")

    metadata = dict(
        n_train_clusters=len(train_clusters), n_test_clusters=len(test_clusters),
        n_train_pool=len(train_ids), n_test_pool=len(test_ids),
        cluster_id=args.cluster_id, cluster_coverage=args.cluster_coverage,
    )
    print(f"  clusters: {len(clusters)} total; {len(train_clusters)} train; {len(test_clusters)} test")
    print(f"  sequence pools: {len(train_ids)} train; {len(test_ids)} test")
    print(f"  positives: {len(positives)}; negatives: {len(negatives)} (length-matched)")
    return full_aln, train_seqs, positives, negatives, metadata


def discover_families(data, negatives_file):
    required = {"seed.sto", "full.sto.gz", "members.fasta", negatives_file}
    if required.issubset({path.name for path in data.iterdir()}):
        return [data]
    return sorted(path for path in data.iterdir() if path.is_dir()
                  and required.issubset({child.name for child in path.iterdir()}))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data")
    ap.add_argument("--out", default="results/v3")
    ap.add_argument("--sizes", type=int, nargs="+", default=[1, 2, 5, 10, 20, 50])
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--max-pos", type=int, default=2000)
    ap.add_argument("--neg-ratio", type=int, default=2)
    ap.add_argument("--negatives-file", default="negatives_v2.fasta")
    ap.add_argument("--cluster-id", type=float, default=0.30)
    ap.add_argument("--cluster-coverage", type=float, default=0.80)
    ap.add_argument("--cluster-threads", type=int, default=4)
    ap.add_argument("--train-cluster-fraction", type=float, default=0.80)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    args.max_size = max(args.sizes)
    if args.reps < 1 or args.max_pos < 1 or args.neg_ratio < 1 or args.cluster_threads < 1:
        ap.error("--reps, --max-pos, --neg-ratio, and --cluster-threads must be positive")
    if any(k < 1 for k in args.sizes):
        ap.error("--sizes values must be positive")
    if not 0 < args.cluster_id <= 1 or not 0 < args.cluster_coverage <= 1:
        ap.error("--cluster-id and --cluster-coverage must be between 0 and 1")
    if not 0 < args.train_cluster_fraction < 1:
        ap.error("--train-cluster-fraction must be between 0 and 1")
    require_tools()

    data = Path(args.data)
    if not data.is_dir():
        ap.error(f"data directory does not exist: {data}")
    families = discover_families(data, args.negatives_file)
    if not families:
        ap.error(f"no complete v3 family directories found under {data}")

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)
    rows = []

    for fam_dir in families:
        print(fam_dir.name)
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            aln, train_seqs, positives, negatives, metadata = split_family(fam_dir, args, rng, tmp)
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
                    for method, fn in (
                        ("HMMER", lambda: score_hmmer(aln, chosen, test_fa, labels, tmp)),
                        ("BLASTP", lambda: score_blast(train_seqs, chosen, test_fa, labels, tmp)),
                    ):
                        scores, build_s, search_s = fn()
                        rows.append(dict(
                            family=fam_dir.name, k=k, rep=rep, method=method,
                            roc_auc=roc_auc_score(y, scores),
                            pr_auc=average_precision_score(y, scores),
                            build_s=build_s, search_s=search_s,
                            n_pos=len(positives), n_neg=len(negatives), **metadata,
                        ))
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
