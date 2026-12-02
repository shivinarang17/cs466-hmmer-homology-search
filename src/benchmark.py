"""
This is the main script to run the comparison between HMMER (hmmbuild/hmmsearch) and BLASTP.

DATA INPUT FORMAT:
  data/<FAMILY>/seed.sto         Pfam seed alignment (Stockholm)
  data/<FAMILY>/members.fasta    full-family member sequences (FASTA)
  data/<FAMILY>/negatives.fasta  sequences from unrelated Pfam families (FASTA)

HOW TO RUN:
  python src/benchmark.py --data data --out results
"""

import argparse, bisect, random, shutil, subprocess, tempfile, time
from pathlib import Path
import pandas as pd
from Bio import AlignIO, SeqIO
from Bio.Align import MultipleSeqAlignment
from sklearn.metrics import roc_auc_score, average_precision_score, roc_curve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def acc(name):
    tok = name.split()[0]
    if "|" in tok:
        tok = tok.split("|")[1]
    return tok.split("/")[0].split(".")[0]


def run(cmd):
    """Run an external command and preserve a useful error message."""
    try:
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    except FileNotFoundError as exc:
        raise RuntimeError(
            f"Required executable is not installed or not on PATH: {cmd[0]}"
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or "").strip()
        raise RuntimeError(f"Command failed ({' '.join(map(str, cmd))}): {detail}") from exc


def require_tools():
    missing = [tool for tool in ("hmmbuild", "hmmsearch", "makeblastdb", "blastp")
               if shutil.which(tool) is None]
    if missing:
        raise SystemExit(
            "Missing required command-line tools: " + ", ".join(missing) +
            ". Install HMMER and BLAST+ and make sure they are on PATH."
        )


def write_fasta(path, items):
    with open(path, "w") as f:
        for name, seq in items:
            f.write(f">{name}\n{seq}\n")


def clean(seq):
    return str(seq).replace("-", "").replace(".", "").upper()


def read_fasta(path):
    with open(path) as handle:
        records = [(acc(r.id), clean(r.seq)) for r in SeqIO.parse(handle, "fasta")]
    if not records:
        raise ValueError(f"FASTA file is empty: {path}")
    if any(not seq for _, seq in records):
        raise ValueError(f"FASTA file contains an empty sequence: {path}")
    return records


def select_negatives(positives, negatives, ratio, rng, match_lengths=False):
    """Select negatives, optionally matching the positive length distribution."""
    candidates = list(negatives)
    rng.shuffle(candidates)
    target_count = min(len(candidates), ratio * len(positives))
    if not match_lengths:
        return candidates[:target_count]

    # Repeat positive lengths to preserve the distribution when ratio > 1.
    target_lengths = [len(seq) for _, seq in positives]
    target_lengths = (target_lengths * ratio)[:target_count]
    by_length = sorted((len(item[1]), i, item) for i, item in enumerate(candidates))
    lengths = [row[0] for row in by_length]
    selected = []
    for target in target_lengths:
        if not by_length:
            break
        at = bisect.bisect_left(lengths, target)
        choices = [j for j in (at - 1, at) if 0 <= j < len(by_length)]
        best_distance = min(abs(lengths[j] - target) for j in choices)
        best = [j for j in choices if abs(lengths[j] - target) == best_distance]
        chosen = rng.choice(best)
        selected.append(by_length.pop(chosen)[2])
        lengths.pop(chosen)
    return selected


def blast_best(query_fa, db_fa, tmp, cols="qseqid bitscore pident", evalue=1000,
               threads=1):
    """finds the best hit (by bitscore) per query against db_fa and returns (dict, makedb_time, blast_time)."""
    db = str(tmp / (Path(db_fa).stem + "_db"))
    t0 = time.perf_counter()
    run(["makeblastdb", "-in", str(db_fa), "-dbtype", "prot", "-out", db])
    t1 = time.perf_counter()
    out = tmp / "blast.tsv"
    run(["blastp", "-query", str(query_fa), "-db", db, "-evalue", str(evalue),
         "-max_target_seqs", "1", "-num_threads", str(threads),
         "-outfmt", f"6 {cols}", "-out", str(out)])
    t2 = time.perf_counter()
    best = {}
    for line in out.open():
        q, bits, pid = line.rstrip("\n").split("\t")[:3]
        bits, pid = float(bits), float(pid)
        if q not in best or bits > best[q][0]:
            best[q] = (bits, pid)
    return best, t1 - t0, t2 - t1


def load_family(fam_dir, args, rng, tmp):
    required = [fam_dir / name for name in ("seed.sto", "members.fasta", args.negatives_file)]
    missing = [str(p) for p in required if not p.is_file()]
    if missing:
        raise ValueError(f"{fam_dir.name}: missing required input file(s): {', '.join(missing)}")
    aln = AlignIO.read(fam_dir / "seed.sto", "stockholm")
    if not aln:
        raise ValueError(f"{fam_dir.name}: seed.sto has no aligned sequences")
    seed_acc = {acc(r.id) for r in aln}
    train_seqs = {r.id: clean(r.seq) for r in aln}
    seed_fa = tmp / "seed_all.fa"
    write_fasta(seed_fa, train_seqs.items())

    # positives: members not in the seed, deduplicated by accession and sequence
    pos, seen_acc, seen_seq = [], set(), set()
    for r in SeqIO.parse(fam_dir / "members.fasta", "fasta"):
        a, s = acc(r.id), str(r.seq).upper()
        if a in seed_acc or a in seen_acc or s in seen_seq:
            continue
        seen_acc.add(a); seen_seq.add(s)
        pos.append((a, s))
    n_before = len(pos)

    # leakage filter: drop positives too similar to any seed sequence
    if not pos:
        raise ValueError(f"{fam_dir.name}: no positive test sequences remain before filtering")
    if args.max_id < 100:
        pos_fa = tmp / "pos_all.fa"
        write_fasta(pos_fa, pos)
        best, _, _ = blast_best(pos_fa, seed_fa, tmp, threads=args.leakage_threads)
        pos = [(a, s) for a, s in pos if best.get(a, (0, 0))[1] < args.max_id]
    print(f"  positives: {n_before} -> {len(pos)} after <{args.max_id}% identity filter")
    if len(pos) > args.max_pos:
        rng.shuffle(pos)
        pos = pos[: args.max_pos]
        print(f"  positives capped at {args.max_pos}")

    # negatives: unrelated families; never the family's own members
    neg = [(acc(r.id), clean(r.seq)) for r in SeqIO.parse(fam_dir / args.negatives_file, "fasta")
           if acc(r.id) not in seed_acc and acc(r.id) not in seen_acc]
    neg = select_negatives(pos, neg, args.neg_ratio, rng, args.match_negative_lengths)
    if not pos:
        raise ValueError(f"{fam_dir.name}: leakage filter removed every positive sequence")
    if not neg:
        raise ValueError(f"{fam_dir.name}: no negative test sequences are available")
    suffix = " (length-matched)" if args.match_negative_lengths else ""
    print(f"  negatives: {len(neg)}{suffix}")
    return aln, train_seqs, pos, neg


def score_hmmer(aln, chosen, test_fa, labels, tmp):
    sub = MultipleSeqAlignment([r for r in aln if r.id in chosen])
    sto, hmm, tbl = tmp / "sub.sto", tmp / "sub.hmm", tmp / "hmm.tbl"
    AlignIO.write(sub, sto, "stockholm")
    cmd = ["hmmbuild", "--amino", "--cpu", "1"] + (["--singlemx"] if len(chosen) == 1 else [])
    t0 = time.perf_counter()
    run(cmd + [str(hmm), str(sto)])
    t1 = time.perf_counter()
    run(["hmmsearch", "--cpu", "1", "-E", "1000", "--noali", "--tblout", str(tbl), "-o", "/dev/null",
         str(hmm), str(test_fa)])
    t2 = time.perf_counter()
    sc = {}
    for line in tbl.open():
        if not line.startswith("#"):
            f = line.split()
            sc[f[0]] = float(f[5])
    return [sc.get(i, 0.0) for i in labels], t1 - t0, t2 - t1


def score_blast(train_seqs, chosen, test_fa, labels, tmp):
    db_fa = tmp / "train_sub.fa"
    write_fasta(db_fa, [(i, train_seqs[i]) for i in chosen])
    best, t_db, t_bl = blast_best(test_fa, db_fa, tmp)
    return [best.get(i, (0.0, 0))[0] for i in labels], t_db, t_bl


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data")
    ap.add_argument("--out", default="results")
    ap.add_argument("--sizes", type=int, nargs="+", default=[1, 2, 5, 10, 20, 50])
    ap.add_argument("--reps", type=int, default=20, help="random training subsamples per size")
    ap.add_argument("--max-id", type=float, default=30.0, help="drop test positives with >= this %% identity to any seed seq")
    ap.add_argument("--max-pos", type=int, default=2000, help="cap on test positives per family (keeps runs fast)")
    ap.add_argument("--neg-ratio", type=int, default=10)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--leakage-threads", type=int, default=4,
                    help="CPU threads for the preprocessing leakage filter")
    ap.add_argument("--no-leakage-filter", action="store_true",
                    help="keep positives similar to seed sequences (not recommended)")
    ap.add_argument("--match-negative-lengths", action="store_true",
                    help="sample negatives to match the positive length distribution")
    ap.add_argument("--negatives-file", default="negatives.fasta",
                    help="negative FASTA filename inside each family directory")
    args = ap.parse_args()

    if args.reps < 1 or args.neg_ratio < 1 or args.max_pos < 1 or args.leakage_threads < 1:
        ap.error("--reps, --neg-ratio, --max-pos, and --leakage-threads must be positive")
    if any(k < 1 for k in args.sizes):
        ap.error("--sizes values must be positive")
    if not 0 <= args.max_id <= 100:
        ap.error("--max-id must be between 0 and 100")
    if args.no_leakage_filter:
        args.max_id = 100.0
    require_tools()

    data = Path(args.data)
    if not data.is_dir():
        ap.error(f"data directory does not exist: {data}")
    family_files = {"seed.sto", "members.fasta", "negatives.fasta"}
    if family_files.issubset({p.name for p in data.iterdir()}):
        families = [data]
    else:
        # Ignore data-preparation directories (for example negative_seeds/)
        # that are not complete benchmark families.
        families = sorted(
            p for p in data.iterdir()
            if p.is_dir() and family_files.issubset({child.name for child in p.iterdir()})
        )
    if not families:
        ap.error(f"data directory contains no family directories: {data}")

    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)
    rows, curves = [], {}

    for fam_dir in families:
        fam = fam_dir.name
        print(fam)
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            aln, train_seqs, pos, neg = load_family(fam_dir, args, rng, tmp)
            test = [(f"t{i}", s, 1) for i, (_, s) in enumerate(pos)] + \
                   [(f"t{len(pos)+i}", s, 0) for i, (_, s) in enumerate(neg)]
            test_fa = tmp / "test.fa"
            write_fasta(test_fa, [(n, s) for n, s, _ in test])
            ids = [n for n, _, _ in test]
            y = [l for _, _, l in test]
            all_ids = sorted(train_seqs)
            for k in args.sizes:
                if k > len(all_ids):
                    continue
                for rep in range(args.reps if k < len(all_ids) else 1):
                    chosen = set(rng.sample(all_ids, k))
                    for method, fn in (("HMMER", lambda: score_hmmer(aln, chosen, test_fa, ids, tmp)),
                                       ("BLASTP", lambda: score_blast(train_seqs, chosen, test_fa, ids, tmp))):
                        s, t_build, t_search = fn()
                        rows.append(dict(family=fam, k=k, rep=rep, method=method,
                                         roc_auc=roc_auc_score(y, s), pr_auc=average_precision_score(y, s),
                                         build_s=t_build, search_s=t_search,
                                         n_pos=len(pos), n_neg=len(neg)))
                        if rep == 0:
                            curves[(fam, method, k)] = roc_curve(y, s)[:2]
                    print(f"  k={k} rep={rep} done")
    if not rows:
        raise SystemExit("No benchmark rows were produced. Check family sizes and --sizes.")
    df = pd.DataFrame(rows)
    # plots: metric vs training size (mean +/- sd over reps)
    fams = sorted(df.family.unique())
    fig, axes = plt.subplots(len(fams), 3, figsize=(14, 3.6 * len(fams)), squeeze=False)
    df["total_s"] = df.build_s + df.search_s
    df.to_csv(out / "results.csv", index=False)
    for r, fam in enumerate(fams):
        for c, (col, title) in enumerate([("roc_auc", "ROC-AUC"), ("pr_auc", "PR-AUC"), ("total_s", "Runtime (s)")]):
            ax = axes[r][c]
            for m in ("HMMER", "BLASTP"):
                g = df[(df.family == fam) & (df.method == m)].groupby("k")[col].agg(["mean", "std"]).fillna(0)
                ax.errorbar(g.index, g["mean"], yerr=g["std"], marker="o", capsize=3, label=m)
            ax.set_xscale("log"); ax.set_xlabel("training sequences"); ax.set_title(f"{fam}: {title}")
            ax.legend()
    fig.tight_layout(); fig.savefig(out / "metrics_vs_training_size.png", dpi=200)

    # ROC curves at the largest training size
    fig, axes = plt.subplots(1, len(fams), figsize=(4.5 * len(fams), 4), squeeze=False)
    for ax, fam in zip(axes[0], fams):
        kmax = df[df.family == fam].k.max()
        for m in ("HMMER", "BLASTP"):
            fpr, tpr = curves[(fam, m, kmax)]
            ax.plot(fpr, tpr, label=m)
        ax.plot([0, 1], [0, 1], "k--", lw=0.5)
        ax.set_title(f"{fam} ROC (k={kmax})"); ax.set_xlabel("FPR"); ax.set_ylabel("TPR"); ax.legend()
    fig.tight_layout(); fig.savefig(out / "roc_curves.png", dpi=200)
    summary = df.groupby(["family", "method", "k"])[["roc_auc", "pr_auc", "total_s"]].mean().round(3)
    summary.to_csv(out / "summary.csv")
    print(summary)


if __name__ == "__main__":
    main()
