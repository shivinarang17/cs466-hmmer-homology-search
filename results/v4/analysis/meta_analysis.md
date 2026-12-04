# Benchmark meta-analysis

Generated from the detailed benchmark CSV.

## Dataset and design checks
- **PF00042**: positives=[15], negatives=[30], rows=240
- **PF00046**: positives=[3], negatives=[6], rows=240

## Main findings
- **PF00042 at k=50**: HMMER ROC-AUC=1.000, PR-AUC=1.000, runtime=0.059s; BLASTP ROC-AUC=1.000, PR-AUC=1.000, runtime=3.055s
  - First k where HMMER mean ROC_AUC >= BLASTP: 50
  - First k where HMMER mean PR_AUC >= BLASTP: 50
  - BLASTP/HMMER runtime ratio at k=50: 51.9x
- **PF00046 at k=50**: HMMER ROC-AUC=1.000, PR-AUC=1.000, runtime=0.050s; BLASTP ROC-AUC=1.000, PR-AUC=1.000, runtime=2.902s
  - First k where HMMER mean ROC_AUC >= BLASTP: 2
  - First k where HMMER mean PR_AUC >= BLASTP: 2
  - BLASTP/HMMER runtime ratio at k=50: 58.5x

## Interpretation cautions
- Negatives come from unrelated Pfam families, so the task may be easier than remote-homology detection.
- Training and positive test sequences are separated by whole MMseqs2 clusters; one-time clustering is not included in method runtime.
- This is a seed-only sensitivity analysis; it does not use the Pfam full-family alignment.
- Seed-only test sets are small (15 PF00042 positives and 3 PF00046 positives), so these AUC estimates are less stable than the full-family v3 estimates.
- Near-perfect AUC values should be interpreted with the negative-set design and split strategy in mind.
