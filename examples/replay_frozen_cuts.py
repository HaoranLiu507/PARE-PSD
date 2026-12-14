"""Replay Tables S1 and S2 from paired counts with no waveform downloads.

Run after installing pare-psd with SciPy. The analysis depends only on the
six integer counts and the comparison family size. Expected results in the
CSV are used for checking after the calculation, never for calibration.
"""
import csv
import math
from pathlib import Path

from pare_psd import gamma_counts


def replay(path):
    with path.open(encoding="utf-8", newline="") as src:
        for record in csv.DictReader(src):
            def cells(prefix):
                return tuple(int(record[prefix + suffix]) for suffix in ("_n", "_b_only", "_a_only"))
            result = gamma_counts(target=cells("target"), control=cells("check"),
                                  family_size=int(record["J"]), drift=[0, 0.03]).results[0]
            expected = [float(record[k]) for k in
                        ("DTM_pp", "lo_0", "hi_0", "lo_3", "hi_3")]
            actual = [100 * result["dtm"]]
            for scenario in result["scenarios"]:
                actual.extend(scenario["gain_per_10000"])
            name = "{table} {pool} {A} -> {B} {band} {tail_pct}%".format(**record)
            if not all(math.isclose(x, y, rel_tol=0, abs_tol=1e-6)
                       for x, y in zip(actual, expected)):
                raise ValueError(f"{name}: expected {expected}, observed {actual}")
            yield (name, *actual)


if __name__ == "__main__":
    path = Path(__file__).with_name("frozen_gates.csv")
    rows = list(replay(path))
    if len(rows) != 42:
        raise ValueError("Expected 15 reference settings and 27 full-run settings.")
    print(f"{'Setting':<50s}  {'DTM (pp)':>9s}  {'0 pp':>21s}  {'3 pp':>21s}")
    for label, dtm, l0, u0, l3, u3 in rows:
        print(f"{label:<50s}  {dtm:>9.3f}  [{l0:>9.2f},{u0:>9.2f}]  [{l3:>9.2f},{u3:>9.2f}]")
    print(f"{len(rows)} conditional binomial intervals reproduced at each allowance.")

