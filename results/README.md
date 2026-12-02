# Versioned benchmark results

Each benchmark run is stored in its own versioned directory. Do not overwrite
an earlier run.

## v0

`v0/` contains the initial benchmark results generated before the next fixes.
It used:

- PF00042 with 5,000 sampled full-alignment members
- PF00046 with all 265,094 full-alignment members
- Training sizes `1, 2, 5, 10, 20, 50`
- Five random training subsets per size
- A 30% identity leakage filter
- A cap of 2,000 positives and a negative ratio of 1

This run is the baseline. It should be rerun because the two families were
prepared with different numbers of member sequences and the replicate count is
small.

## v1

Changes from v0:

- PF00042 was regenerated from its complete 32,112-sequence full alignment,
  matching PF00046's complete-alignment preparation.
- Random training subsets increased from 5 to 20 per training size.
- The benchmark default for `--reps` was changed from 5 to 20.

Reason for rerunning:

- Remove the unequal PF00042/PF00046 data-preparation policy.
- Reduce uncertainty caused by the small number of random replicates.

Results:

- v1 contains 480 detailed rows: 2 families x 2 methods x 6 training sizes x
  20 replicates.
- PF00042 retained 2,000 positives and 936 negatives after filtering/capping.
- PF00046 retained 433 positives and 433 negatives after filtering.
- At `k=50`, HMMER and BLASTP reached approximately 0.999-1.000 ROC-AUC and
  PR-AUC for both families.
- At `k=50`, HMMER was approximately 23.5x faster than BLASTP for PF00042 and
  40.8x faster for PF00046.
- HMMER first matched or exceeded BLASTP's mean ROC-AUC at `k=10` for both
  families.

## v2

Changes from v1:

- Expanded the unrelated negative candidate pool from 936 to 7,471 sequences
  using 40 additional Pfam seed families.
- Enabled length-matched negative sampling with `--match-negative-lengths`.
- Used `--neg-ratio 2`, producing 4,000 negatives for PF00042 and 866 for
  PF00046.
- Kept the v1 full-alignment preparation and 20 random replicates.

Reason for rerunning:

- Reduce the chance that the classifier could exploit an uncontrolled length
  difference between positives and negatives.
- Increase the number of negative examples so the evaluation is less dependent
  on a small negative pool.

Results:

- v2 contains 480 detailed rows, using 20 replicates for each method and
  training size.
- At `k=1`, ROC-AUC was 0.780 for BLASTP versus 0.611 for HMMER on PF00042,
  and 0.807 versus 0.645 on PF00046.
- By `k=5`, both methods were approximately 0.95 or higher in ROC-AUC for both
  families.
- At `k=50`, both methods were approximately 0.999-1.000 ROC-AUC and PR-AUC.
- At `k=50`, HMMER was approximately 31.8x faster than BLASTP for PF00042 and
  49.6x faster for PF00046.
- The harder negative set reduced early PR-AUC, especially for HMMER, while
  the high-training-size results remained near-perfect.

## v3

Changes from v2:

- Added `benchmark_v3.py`, leaving the original `benchmark.py` unchanged.
- Clustered every full-family sequence with MMseqs2 at 30% minimum identity
  and 80% coverage.
- Assigned whole clusters to training or testing instead of filtering test
  positives by identity to the seed.
- Built HMMER and BLASTP from the same training-side sequences.
- Kept v2's expanded, length-matched negative pool, 2:1 negative ratio, and
  20 replicates.

Reason for rerunning:

- Implement the cluster-based train/test design described in the proposal.
- Avoid splitting close relatives across training and testing or discarding
  them through the seed-only identity filter.

Results:

- v3 contains 480 detailed rows.
- Each family had 2,000 positives and 4,000 length-matched negatives after
  cluster splitting and capping.
- PF00042 used 200 training clusters and 410 held-out test clusters; PF00046
  used 28 training clusters and 723 held-out test clusters.
- At `k=50`, PF00042 reached 0.993 HMMER ROC-AUC and 0.997 BLASTP ROC-AUC.
- At `k=50`, PF00046 reached 1.000 ROC-AUC with both methods.
- HMMER remained much faster: approximately 47.2x faster than BLASTP for
  PF00042 and 72.9x faster for PF00046 at `k=50`.
- The cluster split made the globin result more conservative than v2, while
  the homeobox result remained near-perfect.

## Future versions

When rerunning after a code or experiment change:

1. Create the next directory (`results/v4/`, then `results/v5/`, and so on).
2. Store that run's CSV files and plots inside the new directory.
3. Add a section below describing exactly what changed from the previous
   version and why the run was repeated.
4. Never modify or replace an older version.

Use this template:

```text
## v4

Changes from v0:
- ...

Reason for rerunning:
- ...

Results:
- ...
```
