# PP-TEST

Implementation and experiment results of *PP-TEST: Lookup-Free Privacy-Preserving Hypothesis Testing Framework using Homomorphic Encryption* (ACM SAC 2027).

PP-TEST evaluates Welch's t-test, the Z-test and the F-test over CKKS ciphertexts and returns an encrypted reject/fail-to-reject decision. For Welch's t-test, the data-dependent critical value is evaluated as a degree-15 Chebyshev polynomial of the inverse degrees of freedom (ApproxTCrit), without table lookup or conversion to MPC.

## Layout

```
engine/        HEaaN context, keys, bootstrapping and ciphertext arithmetic
operators/     Encrypted hypothesis tests (HEhypo_test.py), inverse square root and
               step function (HEapprox.py)
coeffs/        Chebyshev coefficients of the inverse square root, the critical values
               and the step function, and the notebook that generates them
datasets/      Datasets of the six workloads (download.sh for the files not included)
experiments/   experiment1 to experiment4, one folder per experiment of the paper,
               invsqrt (parameter search of the inverse square root), common
results/       GPU results reported in the paper and their summary
figure/        Script of Figure 2
aggregate.py   Builds results/SUMMARY.md from the result CSVs
```

## Experiments

| Folder | Section of the paper |
| --- | --- |
| `experiments/experiment1` | 5.4 Experiment 1: Accuracy of PP-TEST (Table 2); decision agreement in 5.7 |
| `experiments/experiment2` | 5.5 Experiment 2: Critical-Boundary Approximation (Table 3) |
| `experiments/experiment3` | 5.6 Experiment 3: Boundary-Sensitive Decision Evaluation |
| `experiments/experiment4` | 5.7 Experiment 4: Performance Evaluation (Table 4) |
| `experiments/invsqrt` | 2.1.1 CryptoInvSqrt: selection of the Chebyshev degree and the number of Newton iterations |
| `figure/plot_tcrit.py` | Figure 2 |

Each experiment folder has its own README with the setting and the results.

## Workloads

The workloads are defined in `experiments/common/cases.py`. Each compares one attribute between two groups; the full groups are treated as the populations.

| Workload | File | Attribute | Group 1 | Group 2 | N1 / N2 | [L, U] |
| --- | --- | --- | --- | --- | --- | --- |
| `adult_edu_income` | `adult_dataset.csv` | educational-num | Income > 50K | Income <= 50K | 11,687 / 37,155 | [1, 16] |
| `diabetes_labs_readmitted` | `diabetes_130_us_hospitals.csv` | num_lab_procedures | Readmitted < 30 days | No readmission | 11,357 / 54,864 | [1, 132] |
| `credit_limit_default` | `default_of_credit_card_clients.csv` | LIMIT_BAL / 10^4 | Default | No default | 6,636 / 23,364 | [1, 100] |
| `bank_age_subscribed` | `bank-full.csv` | age | Subscribed | Not subscribed | 5,289 / 39,922 | [18, 95] |
| `mtpl_bonusmalus_claim` | `freMTPL2freq.csv` | BonusMalus | At least one claim | No claim | 34,060 / 643,953 | [50, 230] |
| `ppd_price_newbuild` | `pp-2025.csv` | price / 10^4 (GBP), 5th-95th percentile | New build | Existing | 58,501 / 690,234 | [11.385, 84] |

Each workload and significance level uses one sample of n records per group, drawn without replacement under a fixed seed and reused by the repetitions. n comes from a power analysis with effect size d = 0.2 and power 0.8 (`experiments/common/sample_size.py`): 584, 476, 393 and 310 for alpha = 0.01, 0.025, 0.05 and 0.1. [L, U] are the minimum and maximum of the two groups; the Z-test uses the group variances.

The UCI datasets (CC BY 4.0) are included. `freMTPL2freq.csv` (CASdatasets, GPL-2) comes from [Kaggle](https://www.kaggle.com/datasets/karansarpal/fremtpl2-french-motor-tpl-insurance-claims) and `pp-2025.csv` from `datasets/download.sh` (contains HM Land Registry data © Crown copyright and database right 2021, licensed under the Open Government Licence v3.0).

## Environment

| | |
| --- | --- |
| HE library | CryptoLab HEaaN.Stat SDK, HEaaN.Stat-gpu v1.0.0, FGb parameter set (32,768 slots) |
| Image | `cryptolabinc/heaan-stat:1.0.0-gpu` |
| Machine | NVIDIA Tesla V100 (32 GB), two Intel Xeon Silver 4210, 256 GB RAM |

## Run

Inside the HEaaN container, from the repository root:

```
export PYTHONPATH=<repo root>
export PPTEST_DEVICE=gpu                    # cpu or gpu (default: cpu)
export PPTEST_HEAAN_SETTING=<key directory> # default: /heaan_setting/
python3 experiments/experiment1/run_accuracy.py --reps 10
```

The commands of every experiment are in its README. The scripts write to `results/` next to the script, so a new run does not overwrite the results reported in the paper.

## Results

`results/experiment1` to `results/experiment4` hold the GPU results reported in the paper (ten repetitions). `python3 aggregate.py` rebuilds `results/SUMMARY.md`, which contains the numbers of the paper and supplementary breakdowns per significance level and per degrees of freedom.

## License

Apache License 2.0 (see `LICENSE`).
