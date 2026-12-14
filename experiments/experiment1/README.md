# Experiment 1: Accuracy of PP-TEST

Section 5.4 and Table 2 of the paper. The decision agreement reported in Section 5.7 also comes from this experiment.

## Task

Compare the decrypted intermediate values of the encrypted tests with their plaintext (SciPy) counterparts, and the encrypted decision with the plaintext decision.

## Setting

- Six workloads (see the main README), Welch's t-test, the Z-test and the F-test, two-sided significance levels 0.01, 0.025, 0.05 and 0.1, ten repetitions.
- For every workload and significance level, one sample of n records per group (584, 476, 393, 310) is drawn and each repetition encrypts it again.
- The Z-test uses the population variances of the groups.
- The critical value of Welch's t-test is compared as c^2. The critical values of the F-test and the Z-test are public.

## Results (V100, ten repetitions)

Relative error, mean (standard deviation) over every workload, significance level and repetition.

| Test | Statistic RE | 1/df RE | Critical RE | Score RE |
| --- | --- | --- | --- | --- |
| Welch's t | 2.60e-08 (9.79e-08) | 5.79e-07 (1.24e-06) | 1.21e-07 (2.54e-08) | 2.06e-05 (3.55e-05) |
| F | -- | -- | Public | 3.94e-07 (1.07e-06) |
| Z | 5.12e-09 (5.73e-09) | -- | Public | 1.82e-08 (3.99e-08) |

Decision agreement (step output > 0.5 against the plaintext decision): 72 configurations (six workloads, four significance levels, three tests), all 720 runs match.

| Test | Configurations | Runs | Match | Reject / fail to reject |
| --- | --- | --- | --- | --- |
| Welch's t | 24 | 240 | 240 | 18 / 6 |
| F | 24 | 240 | 240 | 15 / 9 |
| Z | 24 | 240 | 240 | 18 / 6 |

## Run

```
python3 experiments/experiment1/run_accuracy.py --reps 10
```

## Output

| File | Contents |
| --- | --- |
| `accuracy_raw.csv` | One row per workload, test, repetition and significance level (with n and seed): plaintext and decrypted statistic, 1/df, critical value, score and p-value, sign and step outputs, and decisions |
| `accuracy_summary.csv` | Per workload, test and significance level: maximum errors over the repetitions and decision match rates |

The results of the paper are in `results/experiment1/`.
