"""Reproduce the three PuBe decisions from aggregate data with no target labels.

Run with the full package installed. The reported FOMs are descriptive inputs
from the paper, never arguments to gamma_counts. Reference counts enter last.
"""
from csv import DictReader
from pathlib import Path

from pare_psd import gamma_counts


def decisions():
    with Path(__file__).with_name("frozen_gates.csv").open(encoding="utf8") as f:
        for row in DictReader(f):
            if (row["pool"], row["A"], row["B"]) != ("PuBe", "CI", "GRU-CI"):
                continue
            def counts(group):
                return tuple(int(row[group + suffix]) for suffix in ("_n", "_b_only", "_a_only"))
            result = gamma_counts(target=counts("target"), control=counts("check"),
                                  family_size=int(row["J"]), drift=[0.03]).results[0]
            lo, hi = result["scenarios"][0]["gain_per_10000"]
            choice = "CI" if hi < 0 else "GRU-CI" if lo > 0 else "Unresolved"
            yield int(row["tail_pct"]), choice, lo, hi, result["dtm"] * 100


if __name__ == "__main__":
    rows = list(decisions())
    print("PARE | 5,675 PuBe pulses | GRU-CI minus CI")
    print("Fitted FOM from the paper: CI 0.914, GRU-CI 1.792")
    print("Before revealing target labels | drift allowance 3 percentage points")
    print("Leakage   PARE choice       Change per 10,000      DTM (pp)")
    for pct, choice, lo, hi, margin in rows:
        print(f"{pct:>6}%   {choice:<12}   [{lo:>7,.0f}, {hi:>7,.0f}]      {margin:>6.2f}")
    print("\nAfter revealing reference labels | neutrons in the same 5,675 pulses")
    reference = {1: (804, 788), 5: (3341, 2727), 10: (3672, 3589)}
    for pct, choice, *_ in rows:
        a, b = reference[pct]
        print(f"{pct:>6}%   CI {a:>5,}   GRU-CI {b:>5,}   Change {b-a:+5,}")
    assert [r[1] for r in rows] == ["Unresolved", "CI", "Unresolved"]
    assert [round(x) for x in rows[1][2:4]] == [-1473, -403]
    assert round(rows[1][4], 2) == 6.83
