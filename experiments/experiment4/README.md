# Experiment 4: Performance Evaluation

Section 5.7 and Table 4 of the paper. The decision agreement over 72 configurations reported in Section 5.7 comes from Experiment 1.

## Task

Measure the execution time and the number of bootstrapping operations of the encrypted tests.

## Setting

- Six workloads, Welch's t-test, the F-test and the Z-test, alpha = 0.05 (n = 393 per group), ten repetitions on the sample of Experiment 1.
- Encryption and decryption are not timed. The statistics part and the decision part are timed separately.
- ApproxTCrit is timed once more on the same encrypted 1/df; this time is part of the Welch total.

## Results (V100, alpha = 0.05, ten repetitions)

Time (s), mean (standard deviation). Statistic is the statistics part of Welch's t-test (Algorithms 1 and 2).

| Workload | Welch total | Welch statistic | ApproxTCrit | Welch #BTS | F total | F #BTS | Z total | Z #BTS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `adult_edu_income` | 4.41 (1.57) | 2.24 (0.95) | 0.42 (0.16) | 10 | 2.17 (0.47) | 4 | 2.23 (0.50) | 4 |
| `diabetes_labs_readmitted` | 6.36 (1.29) | 3.57 (0.94) | 0.50 (0.11) | 10 | 2.12 (0.51) | 4 | 2.21 (0.44) | 4 |
| `credit_limit_default` | 6.41 (1.18) | 3.59 (0.78) | 0.50 (0.12) | 10 | 2.16 (0.55) | 4 | 2.14 (0.49) | 4 |
| `bank_age_subscribed` | 6.28 (1.13) | 3.54 (0.82) | 0.49 (0.14) | 10 | 2.31 (0.52) | 4 | 2.18 (0.50) | 4 |
| `mtpl_bonusmalus_claim` | 6.26 (1.29) | 3.48 (0.86) | 0.49 (0.12) | 10 | 2.18 (0.49) | 4 | 2.21 (0.34) | 4 |
| `ppd_price_newbuild` | 6.48 (1.16) | 3.68 (0.75) | 0.50 (0.13) | 10 | 2.08 (0.61) | 4 | 1.86 (0.34) | 4 |

## Run

```
python3 experiments/experiment4/run_performance.py --reps 10
```

## Output

| File | Contents |
| --- | --- |
| `performance_raw.csv` | One row per workload, test and repetition (with n and seed): statistics, decision and ApproxTCrit times, bootstrapping counts of both parts, and the decisions |

The results of the paper are in `results/experiment4/`.
