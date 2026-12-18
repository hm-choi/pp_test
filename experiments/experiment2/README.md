# Experiment 2: Critical-Boundary Approximation

Section 5.5 and Table 3 of the paper.

## Task

Compare Chebyshev approximations of the squared two-sided t critical value t_{1-alpha/2, df}^2 built over the degrees of freedom df (Direct-DF) and over the inverse degrees of freedom u = 1/df (Inverse-DF, ApproxTCrit).

## Setting

- Reference: SciPy `t.ppf`. Error: relative error, reported as MaxRE and MRE.
- Two df ranges, [3, 10^3] and [3, 10^5], each with 65,536 df values log-spaced over the range, packed into two ciphertexts.
- Degrees 7, 15, 31, 63 and 127.
- Inverse-DF uses the stored coefficients `coeffs/t_critical_coeffs.py`, fitted on u in [0, 1]. Direct-DF fits a polynomial on the df range and encrypts df directly.
- Encrypted evaluation: alpha = 0.05, ten repetitions. The plaintext part covers all four significance levels.

## Results (V100, alpha = 0.05, ten repetitions)

Mean (standard deviation). PP-TEST uses degree 15.

df in [3, 10^3]:

| Degree | Direct-DF MaxRE | Direct-DF MRE | Inverse-DF MaxRE | Inverse-DF MRE |
| --- | --- | --- | --- | --- |
| 7 | 5.17e-01 (1.92e-10) | 6.67e-02 (7.70e-13) | 9.42e-04 (4.28e-08) | 5.41e-04 (2.72e-10) |
| **15** | 3.23e-01 (2.84e-09) | 3.87e-02 (5.10e-12) | **5.16e-07** (4.49e-08) | **4.39e-08** (1.26e-10) |
| 31 | 9.23e-02 (1.18e-08) | 1.22e-02 (1.42e-11) | 5.32e-07 (3.90e-08) | 4.38e-08 (1.16e-10) |
| 63 | 6.11e-03 (3.23e-08) | 8.65e-04 (3.29e-11) | 5.67e-07 (8.10e-08) | 4.40e-08 (8.39e-11) |
| 127 | 2.12e-05 (3.94e-08) | 3.18e-06 (2.97e-11) | 5.53e-07 (9.61e-08) | 4.39e-08 (8.13e-11) |

df in [3, 10^5]:

| Degree | Direct-DF MaxRE | Direct-DF MRE | Inverse-DF MaxRE | Inverse-DF MRE |
| --- | --- | --- | --- | --- |
| 7 | 6.20e-01 (3.53e-11) | 6.72e-02 (6.22e-13) | 1.01e-03 (5.88e-08) | 7.38e-04 (2.17e-10) |
| **15** | 6.16e-01 (9.93e-11) | 6.41e-02 (6.88e-13) | **5.40e-07** (7.92e-08) | **4.26e-08** (1.30e-10) |
| 31 | 6.02e-01 (5.13e-10) | 5.66e-02 (3.57e-12) | 5.15e-07 (5.25e-08) | 4.26e-08 (8.98e-11) |
| 63 | 5.51e-01 (1.15e-08) | 4.27e-02 (2.68e-11) | 5.09e-07 (6.77e-08) | 4.26e-08 (1.62e-10) |
| 127 | 4.00e-01 (1.26e-07) | 2.66e-02 (2.79e-10) | 5.19e-07 (4.83e-08) | 4.26e-08 (1.33e-10) |

The plaintext MaxRE for every significance level is in `results/SUMMARY.md`.

## Run

```
python3 experiments/experiment2/run_critical_boundary.py --part plain
python3 experiments/experiment2/run_critical_boundary.py --part he --reps 10 --alphas 0.05
```

## Output

| File | Contents |
| --- | --- |
| `plaintext.csv` | Plaintext MaxRE and MRE per df range, method, degree and significance level, with MaxRE per df band |
| `he_raw.csv` | Encrypted evaluation per df range, method, degree and repetition: bootstrapping count, levels, MaxRE and MRE |

The results of the paper are in `results/experiment2/`.
