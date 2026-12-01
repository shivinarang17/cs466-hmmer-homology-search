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

## Future versions

When rerunning after a code or experiment change:

1. Create the next directory (`results/v2/`, then `results/v3/`, and so on).
2. Store that run's CSV files and plots inside the new directory.
3. Add a section below describing exactly what changed from the previous
   version and why the run was repeated.
4. Never modify or replace an older version.

Use this template:

```text
## v2

Changes from v0:
- ...

Reason for rerunning:
- ...

Results:
- ...
```
