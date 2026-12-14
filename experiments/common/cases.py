"""Workloads shared by the PP-TEST experiments.

Each workload compares one attribute between two groups. The full groups are
the populations: their variances are the public variances of the Z-test, and
[L, U] (minimum and maximum of the two groups) is the public input interval.
The tests run on n records per group drawn without replacement, n =
sample_size(alpha), with a fixed seed per workload and significance level.

Sources, files in datasets/:
- Adult, Diabetes 130-US Hospitals for Years 1999-2008, Default of Credit Card
  Clients (converted from the original .xls without changes), Bank Marketing
  (UCI Machine Learning Repository, CC BY 4.0);
- freMTPL2freq.csv (CASdatasets, GPL-2), not included (see the README);
- pp-2025.csv (HM Land Registry Price Paid Data 2025, OGL v3.0), not included
  (datasets/download.sh).
"""

from pathlib import Path

import numpy as np
import pandas as pd

from common.sample_size import sample_size


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATASET_DIR = PROJECT_ROOT / "datasets"

SEED = 20_261_214
PPD_TRIM = 5.0  # percent cut from each tail of the pooled prices


def _select(df, group_column, group_value, value_column, scale=1.0):

    return df.loc[df[group_column] == group_value, value_column].to_numpy(dtype=np.float64) / scale


def load_cases():

    adult = pd.read_csv(DATASET_DIR / "adult_dataset.csv")
    diabetes = pd.read_csv(
        DATASET_DIR / "diabetes_130_us_hospitals.csv",
        usecols=["readmitted", "num_lab_procedures"],
    )
    credit = pd.read_csv(DATASET_DIR / "default_of_credit_card_clients.csv")
    bank = pd.read_csv(DATASET_DIR / "bank-full.csv", sep=";")
    mtpl = pd.read_csv(DATASET_DIR / "freMTPL2freq.csv", usecols=["ClaimNb", "BonusMalus"])
    mtpl["claim"] = mtpl["ClaimNb"] > 0
    # No header; columns 1 price, 5 old/new (Y = new build), 14 category (A = standard price paid).
    ppd = pd.read_csv(DATASET_DIR / "pp-2025.csv", header=None, usecols=[1, 5, 14])
    ppd = ppd[ppd[14] == "A"]
    lo, hi = ppd[1].quantile([PPD_TRIM / 100.0, 1.0 - PPD_TRIM / 100.0])
    ppd = ppd[ppd[1].between(lo, hi)]

    raw = {
        "adult_edu_income": (
            "Adult educational-num: >50K vs <=50K",
            _select(adult, "income", ">50K", "educational-num"),
            _select(adult, "income", "<=50K", "educational-num"),
        ),
        "diabetes_labs_readmitted": (
            "Diabetes 130 num_lab_procedures: readmitted <30 days vs not readmitted",
            _select(diabetes, "readmitted", "<30", "num_lab_procedures"),
            _select(diabetes, "readmitted", "NO", "num_lab_procedures"),
        ),
        "credit_limit_default": (
            "Credit card LIMIT_BAL/10^4: default vs no default",
            _select(credit, "default payment next month", 1, "LIMIT_BAL", 10_000.0),
            _select(credit, "default payment next month", 0, "LIMIT_BAL", 10_000.0),
        ),
        "bank_age_subscribed": (
            "Bank Marketing age: subscribed vs not subscribed",
            _select(bank, "y", "yes", "age"),
            _select(bank, "y", "no", "age"),
        ),
        "mtpl_bonusmalus_claim": (
            "freMTPL2 BonusMalus: at least one claim vs no claim",
            _select(mtpl, "claim", True, "BonusMalus"),
            _select(mtpl, "claim", False, "BonusMalus"),
        ),
        "ppd_price_newbuild": (
            f"Price Paid 2025 price/10^4, {PPD_TRIM:g}% trimmed per tail: new build vs existing",
            _select(ppd, 5, "Y", 1, 10_000.0),
            _select(ppd, 5, "N", 1, 10_000.0),
        ),
    }

    cases = {}

    for w, (name, (title, x1, x2)) in enumerate(raw.items()):
        L = float(min(np.min(x1), np.min(x2)))
        U = float(max(np.max(x1), np.max(x2)))

        cases[name] = {
            "name": name,
            "title": title,
            "index": w,
            "pop1": x1,
            "pop2": x2,
            "N1": len(x1),
            "N2": len(x2),
            "var1": float(np.var(x1)),
            "var2": float(np.var(x2)),
            "L": L,
            "U": U,
            "R": U - L,
        }

    return cases


def sample(case, alpha):

    # n records per group without replacement; returns (x1, x2, n, seed).
    n = sample_size(alpha)
    seed = SEED + 1_000 * case["index"] + round(alpha * 1_000)
    rng = np.random.default_rng(seed)

    return rng.choice(case["pop1"], n, replace=False), rng.choice(case["pop2"], n, replace=False), n, seed
