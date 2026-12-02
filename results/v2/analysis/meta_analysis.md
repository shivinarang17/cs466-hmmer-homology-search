# Benchmark meta-analysis

Generated from the detailed benchmark CSV.

## Dataset and design checks
- **PF00042**: positives=[2000], negatives=[4000], rows=240
- **PF00046**: positives=[433], negatives=[866], rows=240

## Main findings
- **PF00042 at k=50**: HMMER ROC-AUC=0.999, PR-AUC=0.999, runtime=1.466s; BLASTP ROC-AUC=0.999, PR-AUC=0.998, runtime=46.627s
  - First k where HMMER mean ROC_AUC >= BLASTP: 20
  - First k where HMMER mean PR_AUC >= BLASTP: 10
  - BLASTP/HMMER runtime ratio at k=50: 31.8x
- **PF00046 at k=50**: HMMER ROC-AUC=1.000, PR-AUC=1.000, runtime=0.153s; BLASTP ROC-AUC=1.000, PR-AUC=1.000, runtime=7.615s
  - First k where HMMER mean ROC_AUC >= BLASTP: 10
  - First k where HMMER mean PR_AUC >= BLASTP: 10
  - BLASTP/HMMER runtime ratio at k=50: 49.6x

## Interpretation cautions
- Negatives come from unrelated Pfam families, so the task may be easier than remote-homology detection.
- This analysis summarizes repeated random subsets; it does not replace cluster-based train/test splitting.
- Runtime includes profile/database construction and search, but not the one-time leakage-filter preprocessing.
- Near-perfect AUC values should be interpreted with the negative-set design and leakage controls in mind.
