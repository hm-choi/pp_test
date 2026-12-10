"""Finite populations of the Z-test workloads.

Writes <workload>/<group>.npy and populations.json (size, mean, population
variance, min and max per group; [L, U] per workload) from the raw files of
download.sh.

Workloads:
- acs_hours_sex: ACS 2024 1-year PUMS, WKHP not blank (age 16+, worked in the
  past 12 months; 99 = 99 or more), male vs female;
- natality_weight_smoking: Natality 2025, singleton births, DBWT != 9999,
  CIG_REC in {Y, N}, birth weight (g), smoker vs nonsmoker;
- hmda_rate_sex: HMDA 2025, originated conventional first-lien 30-year home
  purchase, principal residence, site-built 1 unit, no co-applicant, no
  reverse mortgage / open-end / business purpose, interest rate (%), male vs
  female;
- ppd_price_newbuild: Price Paid 2025, category A, price (GBP 1,000), new
  build vs existing;
- ppd_price_newbuild_clip: the same, price in [10, 2000].

[L, U]: min and max of the two groups ([10, 2000] for the clipped workload).

Run (cwd = project root):
    python3 datasets/population/prepare.py [--raw datasets/population/raw]
"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

NATALITY_FILE = "natality2025/Nat2025PublicUS.c20260624.r20260922.txt"
PPD_CLIP = (10.0, 2000.0)


def acs(raw):

    groups = {"male": [], "female": []}

    for name in ("psam_pusa.csv", "psam_pusb.csv"):
        with open(raw / "acs2024" / name, newline="") as file:
            reader = csv.reader(file)
            header = next(reader)
            i_sex, i_wkhp = header.index("SEX"), header.index("WKHP")

            for row in reader:
                if row[i_wkhp] != "":
                    groups["male" if row[i_sex] == "1" else "female"].append(int(row[i_wkhp]))

    return groups


def natality(raw):

    # Fixed width (2025 user guide, 1-based): CIG_REC 269, DPLURAL 454,
    # DBWT 504-507.
    groups = {"smoker": [], "nonsmoker": []}

    with open(raw / NATALITY_FILE, "rb") as file:
        for line in file:
            cig, plurality, weight = line[268:269], line[453:454], line[503:507]

            if plurality == b"1" and weight != b"9999" and cig in (b"Y", b"N"):
                groups["smoker" if cig == b"Y" else "nonsmoker"].append(int(weight))

    return groups


def hmda(raw):

    groups = {"male": [], "female": []}
    keep = {
        "loan_purpose": "1", "loan_term": "360", "occupancy_type": "1", "lien_status": "1",
        "derived_dwelling_category": "Single Family (1-4 Units):Site-Built", "total_units": "1",
        "co-applicant_sex": "5", "reverse_mortgage": "2", "open-end_line_of_credit": "2",
        "business_or_commercial_purpose": "2",
    }

    with open(raw / "hmda_2025_originated_conventional.csv", newline="") as file:
        for row in csv.DictReader(file):
            if row["derived_sex"] not in ("Male", "Female") or row["interest_rate"] == "NA":
                continue

            if all(row[k] == v for k, v in keep.items()):
                groups[row["derived_sex"].lower()].append(float(row["interest_rate"]))

    return groups


def ppd(raw):

    # No header; 0-based columns: 1 price, 5 old/new (Y = new build),
    # 14 PPD category (A = standard).
    groups = {"new": [], "existing": []}

    with open(raw / "pp-2025.csv", newline="") as file:
        for row in csv.reader(file):
            if row[14] == "A":
                groups["new" if row[5] == "Y" else "existing"].append(int(row[1]) / 1000.0)

    return groups


def clip(groups, lo, hi):

    return {k: [x for x in v if lo <= x <= hi] for k, v in groups.items()}


def save(out, name, groups, interval=None):

    stats = {}
    (out / name).mkdir(parents=True, exist_ok=True)

    for group, values in groups.items():
        x = np.asarray(values, dtype=np.float64)
        np.save(out / name / f"{group}.npy", x)
        stats[group] = {"size": int(x.size), "mean": float(x.mean()), "var": float(x.var()),
                        "min": float(x.min()), "max": float(x.max())}

    lo = interval[0] if interval else min(s["min"] for s in stats.values())
    hi = interval[1] if interval else max(s["max"] for s in stats.values())
    print(f"{name}: " + ", ".join(f"{g} {s['size']}" for g, s in stats.items()) + f", [L, U] = [{lo:g}, {hi:g}]")

    return {"groups": stats, "L": lo, "U": hi}


def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--raw", type=Path, default=HERE / "raw")
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()

    summary = {}
    summary["acs_hours_sex"] = save(args.out, "acs_hours_sex", acs(args.raw))
    summary["natality_weight_smoking"] = save(args.out, "natality_weight_smoking", natality(args.raw))
    summary["hmda_rate_sex"] = save(args.out, "hmda_rate_sex", hmda(args.raw))

    groups = ppd(args.raw)
    summary["ppd_price_newbuild"] = save(args.out, "ppd_price_newbuild", groups)
    summary["ppd_price_newbuild_clip"] = save(args.out, "ppd_price_newbuild_clip", clip(groups, *PPD_CLIP), PPD_CLIP)

    (args.out / "populations.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"saved {args.out / 'populations.json'}")


if __name__ == "__main__":
    main()
