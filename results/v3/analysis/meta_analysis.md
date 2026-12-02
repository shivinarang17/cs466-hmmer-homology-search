# Benchmark meta-analysis

Generated from the detailed benchmark CSV.

## Dataset and design checks
- **PF00042**: positives=[2000], negatives=[4000], rows=240
- **PF00046**: positives=[2000], negatives=[4000], rows=240

## Main findings
- **PF00042 at k=50**: HMMER ROC-AUC=0.993, PR-AUC=0.990, runtime=0.725s; BLASTP ROC-AUC=0.997, PR-AUC=0.995, runtime=34.250s
  - First k where HMMER mean ROC_AUC >= BLASTP: not observed
  - First k where HMMER mean PR_AUC >= BLASTP: not observed
  - BLASTP/HMMER runtime ratio at k=50: 47.2x
- **PF00046 at k=50**: HMMER ROC-AUC=1.000, PR-AUC=1.000, runtime=0.267s; BLASTP ROC-AUC=1.000, PR-AUC=1.000, runtime=19.506s
  - First k where HMMER mean ROC_AUC >= BLASTP: not observed
  - First k where HMMER mean PR_AUC >= BLASTP: not observed
  - BLASTP/HMMER runtime ratio at k=50: 72.9x

## Interpretation cautions
- Negatives come from unrelated Pfam families, so the task may be easier than remote-homology detection.
- Training and positive test sequences are separated by whole MMseqs2 clusters; one-time clustering is not included in method runtime.
- Near-perfect AUC values should be interpreted with the negative-set design and split strategy in mind.
