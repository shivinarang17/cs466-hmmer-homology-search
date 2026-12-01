# HMMER vs. BLASTP homology-search benchmark

CS 466 final project by Shivi Narang (`shivin2`) and Divya Thumu (`dthum`).

This project measures how profile-HMM search (HMMER) compares with sequence
similarity search (BLASTP) when the number of training sequences changes.
Each family is evaluated on held-out positives and unrelated negatives using
ROC-AUC, PR-AUC, and build/search runtime.

## Requirements

- Python 3.10+
- HMMER (`hmmbuild`, `hmmsearch`)
- BLAST+ (`makeblastdb`, `blastp`)
- Python packages in `requirements.txt`

Install Python dependencies with:

```bash
python -m pip install -r requirements.txt
```

## Input layout

Create one directory per protein family:

```text
data/
  PF00001/
    seed.sto          # Pfam Stockholm seed alignment
    members.fasta     # family members; seed members are excluded automatically
    negatives.fasta   # unrelated-family sequences
```

To convert a Pfam Stockholm full alignment into a FASTA file:

```bash
python sto_to_fasta.py full_alignment.sto.gz data/PF00001/members.fasta 2000
```

The converter uses a fixed random seed so the same input produces the same
subset. The benchmark also removes positive sequences with at least 30%
identity to a seed sequence by default to reduce train/test leakage.

## Run the experiment

```bash
python benchmark.py --data data --out results
```

Useful options include `--sizes 1 2 5 10 20 50`, `--reps 5`, `--max-pos 2000`,
`--neg-ratio 10`, and `--seed 0`. Use `--no-leakage-filter` only for a
deliberate ablation.

The output directory contains:

- `results.csv`: every family/method/training-size replicate
- `summary.csv`: means grouped by family, method, and training size
- `metrics_vs_training_size.png`: ROC-AUC, PR-AUC, and runtime plots
- `roc_curves.png`: ROC curves at the largest available training size

## Design notes

Training subsets are sampled from the seed alignment. HMMER builds a profile
from the selected aligned sequences; BLASTP searches a database containing
the corresponding ungapped sequences. The same held-out test set is scored by
both methods for each replicate. Runtime includes database/profile build time
and search time, and all external searches use one CPU for comparability.
