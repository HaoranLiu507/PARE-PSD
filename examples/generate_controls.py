"""Generate three independent synthetic CSVs locally. No external data needed."""

import argparse
import csv
import random
from pathlib import Path


def generate(destination):
    destination.mkdir(parents=True)
    rng = random.Random(1057)
    for run, n, fraction in [("c1", 1500, 0), ("c2", 1500, 0), ("target", 3500, .6)]:
        with (destination/(run+".csv")).open("x", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(["event_id", "Original", "Candidate"])
            for i in range(n):
                neutron = rng.random() < fraction
                shared = rng.gauss(0, .8)
                a = shared + rng.gauss(0, .6) + 2*neutron
                b = shared + rng.gauss(0, .6) + 3*neutron
                writer.writerow([f"{run}-{i}", round(a, 6), round(b, 6)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("destination", type=Path, help="New directory")
    destination = p.parse_args().destination
    try:
        generate(destination)
    except FileExistsError:
        p.error(f"{destination} already exists. Reuse the example files or choose a new directory.")
