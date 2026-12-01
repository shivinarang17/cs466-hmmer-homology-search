# Benchmark meta-analysis

Generated from the detailed benchmark CSV.

## Dataset and design checks
- **PF00042**: positives=[847], negatives=[847], rows=60
- **PF00046**: positives=[433], negatives=[433], rows=60

## Main findings
- **PF00042 at k=50**: HMMER ROC-AUC=0.999, PR-AUC=0.999, runtime=0.323s; BLASTP ROC-AUC=0.998, PR-AUC=0.998, runtime=9.982s
  - First k where HMMER mean ROC_AUC >= BLASTP: 10
  - First k where HMMER mean PR_AUC >= BLASTP: 20
  - BLASTP/HMMER runtime ratio at k=50: 30.9x
- **PF00046 at k=50**: HMMER ROC-AUC=1.000, PR-AUC=1.000, runtime=0.095s; BLASTP ROC-AUC=1.000, PR-AUC=1.000, runtime=4.348s
  - First k where HMMER mean ROC_AUC >= BLASTP: 5
  - First k where HMMER mean PR_AUC >= BLASTP: 20
  - BLASTP/HMMER runtime ratio at k=50: 45.8x

## Interpretation cautions
- Negatives come from unrelated Pfam families, so the task may be easier than remote-homology detection.
- This analysis summarizes repeated random subsets; it does not replace cluster-based train/test splitting.
- Runtime includes profile/database construction and search, but not the one-time leakage-filter preprocessing.
- Near-perfect AUC values should be interpreted with the negative-set design and leakage controls in mind.
