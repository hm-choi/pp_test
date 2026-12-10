"""Z-test samples drawn from the finite populations of
datasets/population/prepare.py.

Comparisons per workload:
- diff : group 1 vs group 2;
- same : two samples of one group (H0 true).

Groups are sampled independently with replacement. Sizes: n1 = n2 = n for n in
SIZES, plus a proportional split of PROPORTIONAL_TOTAL (diff only). Each
sample has a fixed seed (seed()).
"""

import json
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
POPULATION_DIR = PROJECT_ROOT / "datasets" / "population"

SIZES = (1_024, 4_096, 16_384, 32_768, 65_536)
PROPORTIONAL_TOTAL = 65_536
SEED = 20_261_210

# Workload: ((group 1, group 2) of diff, group of same, value divisor).
WORKLOADS = {
    "acs_hours_sex": (("male", "female"), "male", 1.0),
    "natality_weight_smoking": (("smoker", "nonsmoker"), "nonsmoker", 1.0),
    "hmda_rate_sex": (("male", "female"), "male", 1.0),
    "ppd_price_newbuild": (("new", "existing"), "existing", 1.0),
    "ppd_price_newbuild_clip": (("new", "existing"), "existing", 1.0),
}


def designs(sizes, groups):

    # (design, n1, n2); groups: population sizes for the proportional split.
    out = [(f"n{n}", n, n) for n in sizes]

    if groups is not None:
        total = groups[0] + groups[1]
        n1 = round(PROPORTIONAL_TOTAL * groups[0] / total)
        out.append(("proportional", n1, PROPORTIONAL_TOTAL - n1))

    return out


def seed(w, c, d, rep):

    return SEED + 100_000 * w + 10_000 * c + 100 * d + rep


def load_ztest_cases(workloads="all", sizes=SIZES):

    # {case name: case}; case["sample"](rep) -> (x1, x2, seed).
    summary = json.loads((POPULATION_DIR / "populations.json").read_text())
    names = list(WORKLOADS) if workloads == "all" else workloads.split(",")
    cases = {}

    for w, name in enumerate(WORKLOADS):
        if name not in names:
            continue

        (g1, g2), g_same, scale = WORKLOADS[name]
        stats = summary[name]["groups"]
        values = {g: np.load(POPULATION_DIR / name / f"{g}.npy") / scale for g in {g1, g2, g_same}}
        L, U = summary[name]["L"] / scale, summary[name]["U"] / scale

        comparisons = [("diff", g1, g2, (stats[g1]["size"], stats[g2]["size"])),
                       ("same", g_same, g_same, None)]

        for c, (comparison, a, b, sizes_ab) in enumerate(comparisons):
            for d, (design, n1, n2) in enumerate(designs(sizes, sizes_ab)):

                def sample(rep, a=a, b=b, n1=n1, n2=n2, key=(w, c, d), values=values):
                    s = seed(*key, rep)
                    rng = np.random.default_rng(s)
                    return rng.choice(values[a], n1), rng.choice(values[b], n2), s

                cases[f"{name}:{comparison}:{design}"] = {
                    "workload": name, "comparison": comparison, "design": design,
                    "group1": a, "group2": b, "n1": n1, "n2": n2,
                    "var1": stats[a]["var"] / scale ** 2, "var2": stats[b]["var"] / scale ** 2,
                    "L": L, "U": U, "R": U - L, "sample": sample,
                }

    return cases
