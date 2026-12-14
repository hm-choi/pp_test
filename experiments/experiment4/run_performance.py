"""Execution time and bootstrapping counts of the encrypted hypothesis tests.

For every workload (experiments/common/cases.py), test and repetition on one
sample of n = sample_size(alpha) records per group: the statistics part and
the decision part are timed separately (encryption and decryption excluded),
together with their bootstrap counts. The Z-test uses the population variances
of the groups.
For Welch's t-test, ApproxTCrit alone is timed once more on the same
encrypted 1/df (it is part of the decision). The decision is decrypted after
timing only to check it against the plaintext decision.

Run (inside the HEaaN container, cwd = project root):
    python3 experiments/experiment4/run_performance.py
"""

import argparse
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.append(str(PROJECT_ROOT))
sys.path.append(str(PROJECT_ROOT / "experiments"))

from common.cases import load_cases, sample
from common.he_utils import completed, first, make_engine, open_append, timed
from common.plain import f_plain, welch_plain, z_plain


ALPHAS = [0.05]
CRITICAL_LOG_DEGREE = 4  # degree 15
REPS = 2
TESTS = ["welch", "f", "z"]

RESULT_DIR = Path(__file__).resolve().parent / "results"

RAW_FIELDS = [
    "case", "test", "rep", "alpha", "n", "seed",
    "stats_time", "decision_time", "total_time", "stats_bootstraps", "decision_bootstraps",
    "critical_time", "plain_decision", "step_decision",
]


def run(ht, test, case, n, c1, c2, alpha, p):

    R = case["R"]

    if test == "welch":
        st_, st, sb = timed(ht, lambda: ht.HE_Welch_statistics(c1, c2, n, n, R))
    elif test == "f":
        st_, st, sb = timed(ht, lambda: ht.HE_F_statistics(c1, c2, n, n, R))
    else:
        st_, st, sb = timed(ht, lambda: ht.HE_Z_statistic(c1, c2, n, n, case["var1"], case["var2"], R))

    if test == "welch":
        step, dt, db = timed(ht, lambda: ht.HE_Welch_decision(st_, alpha, CRITICAL_LOG_DEGREE))
        _, ct, _ = timed(ht, lambda: ht._critical_value_from_inv_df(
            st_["inv_df"], alpha, CRITICAL_LOG_DEGREE, min_output_level=5))
    elif test == "f":
        step, dt, db = timed(ht, lambda: ht.HE_F_decision(st_, p["fl"], p["fu"]))
        ct = ""
    else:
        step, dt, db = timed(ht, lambda: ht.HE_Z_decision(st_, alpha))
        ct = ""

    return {"alpha": alpha, "stats_time": st, "decision_time": dt, "total_time": st + dt,
            "stats_bootstraps": sb, "decision_bootstraps": db, "critical_time": ct,
            "plain_decision": int(p["score"] > 0.0), "step": step}


def main():

    global ALPHAS

    parser = argparse.ArgumentParser()
    parser.add_argument("--reps", type=int, default=REPS)
    parser.add_argument("--cases", default="all")
    parser.add_argument("--tests", default=",".join(TESTS))
    parser.add_argument("--alphas", default=",".join(str(a) for a in ALPHAS))
    parser.add_argument("--out-dir", type=Path, default=RESULT_DIR)
    args = parser.parse_args()

    ALPHAS = [float(a) for a in args.alphas.split(",")]
    args.out_dir.mkdir(parents=True, exist_ok=True)
    raw_path = args.out_dir / "performance_raw.csv"

    from engine.HEdata import Message
    from operators.HEhypo_test import HEHypothesisTesting

    engine = make_engine()
    cases = load_cases()

    if args.cases != "all":
        cases = {k: v for k, v in cases.items() if k in args.cases.split(",")}

    done = completed(raw_path, ("case", "test", "alpha", "rep"), 1)
    file, writer = open_append(raw_path, RAW_FIELDS)

    for case_name, case in cases.items():
        for alpha in ALPHAS:
            x1, x2, n, seed = sample(case, alpha)
            plain = {
                "welch": welch_plain(x1, x2, alpha),
                "f": f_plain(x1, x2, alpha),
                "z": z_plain(x1, x2, alpha, case["var1"], case["var2"]),
            }

            for test in args.tests.split(","):
                ht = HEHypothesisTesting(engine)

                for rep in range(args.reps):
                    if (case_name, test, str(alpha), str(rep)) in done:
                        continue

                    c1 = engine.enc(Message(x1, engine.log_slots))
                    c2 = engine.enc(Message(x2, engine.log_slots))
                    row = run(ht, test, case, n, c1, c2, alpha, plain[test])
                    row.update(n=n, seed=seed, step_decision=int(first(engine, row.pop("step")) > 0.5))
                    writer.writerow({"case": case_name, "test": test, "rep": rep,
                                     **{k: row.get(k, "") for k in RAW_FIELDS[3:]}})
                    file.flush()
                    print(f"{case_name} {test} alpha={alpha} n={n} rep={rep} total={row['total_time']:.1f}s "
                          f"bts={row['stats_bootstraps'] + row['decision_bootstraps']} "
                          f"match={int(row['step_decision'] == row['plain_decision'])}", flush=True)

    file.close()
    print(f"saved {raw_path}")


if __name__ == "__main__":
    main()
