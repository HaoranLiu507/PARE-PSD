"""Command line entry point. Run python -m pare_psd --help from a checkout."""

import argparse
import csv
import json
from pathlib import Path

from . import __version__, compare_csv, demo, gamma_counts, gamma_csv


def parser():
    p = argparse.ArgumentParser(prog="pare", description="Compare PSD decisions on the same pulses. "
                                "Signed changes are candidate B minus reference A.")
    p.add_argument("--version", action="version", version=f"PARE-PSD {__version__}")
    commands = p.add_subparsers(dest="command", required=True)
    quick = commands.add_parser("demo", help="Run a synthetic example with no input files")
    compare = commands.add_parser("compare", help="Matched retention on one wide CSV")
    gamma = commands.add_parser("gamma", help="Compare using two gamma controls and a mixed target")
    counts = commands.add_parser("counts", help="Use paired discordance counts at frozen cuts")
    commands.add_parser("gui", help="Launch the local CSV desktop tool (Tk)")
    for sub in (quick, compare, gamma, counts):
        sub.add_argument("-o", "--out", type=Path, help="New folder for HTML, CSV and JSON")
    for sub in (compare, gamma):
        sub.add_argument("csv", help="Paired target CSV")
        sub.add_argument("--methods", nargs="+", required=True, help="Column names, in A to B order")
        sub.add_argument("--reverse", nargs="+", default=[], help="Columns with neutron-like low scores")
        sub.add_argument("--by", help="Grouping column, e.g. energy_bin")
        sub.add_argument("--id-col", default="event_id", help="Unique event identifier column")
    compare.add_argument("--retention", type=float, nargs="+", default=[.5], help="Fractions, default 0.5")
    compare.add_argument("--contrast", type=float, nargs="+", help="Joint REB weights, e.g. -1 1")
    compare.add_argument("--k", type=json.loads, help="External neutron total or JSON object by group")
    compare.add_argument("--shape", action="store_true", help="Also report descriptive FOM and RHM (SciPy)")
    gamma.add_argument("--c1", required=True, help="Gamma CSV used to set the thresholds")
    gamma.add_argument("--c2", required=True, help="Fresh gamma CSV used to check leakage. All three samples must be disjoint.")
    gamma.add_argument("--leakage", nargs="+", type=float, required=True, help="Nominal gamma leakage fractions, e.g. 0.05 for 5%%")
    for name, sample in (("target", "Mixed target"), ("control", "Held-out gamma check (C2)")):
        counts.add_argument("--"+name, type=int, nargs=3, required=True, metavar=("N", "B_ONLY", "A_ONLY"),
                            help=sample + " counts at fixed thresholds, ordered total, candidate only, reference only")
    for sub in (counts, gamma):
        sub.add_argument("--drift", type=float, nargs="+", required=True, help="External allowances, 0.03 = 3 pp")
        sub.add_argument("--family-size", type=int, help="Prespecified comparison family (can only increase)")
        sub.add_argument("--alpha", type=float, default=.05, help="Family error probability, default 0.05")
    return p


def main(argv=None):
    p = parser()
    opts = vars(p.parse_args(argv))
    cmd, out = opts.pop("command"), opts.pop("out", None)
    try:
        if cmd == "gui":
            from .gui import launch
            return launch()
        if cmd in ("compare", "gamma"):
            result = (compare_csv if cmd == "compare" else gamma_csv)(opts.pop("csv"), **opts)
        else:
            result = demo() if cmd == "demo" else gamma_counts(**opts)
        print(result.summary())
        if out:
            print("Report:", result.save(out).resolve())
    except (ValueError, OSError, OverflowError, csv.Error) as exc:
        p.error(str(exc))
    return 0
