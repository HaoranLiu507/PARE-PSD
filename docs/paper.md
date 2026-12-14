# Checks against the paper

*Beyond the Figure of Merit: PARE for Label-Free Evaluation of Neutron–Gamma Pulse Shape Discrimination* · Haoran Liu

## Reconstruct the samples in Supplementary Sections II-A and II-B

[Sample assignments](../examples/sample_assignments.csv) lists 16,802 PuBe pulses and 4,394 Texas A&M pulses. Use it with the original validation files to reproduce the sample selection. The CSV contains no waveforms. You can run the count examples below without downloading the original measurements.

| Column | Meaning |
|---|---|
| `archive` | Source dataset, either PuBe or Texas A&M |
| `validation_file` | Original file containing the pulse |
| `data_row_1based` | Data row within that file, starting at 1 |
| `quota_order_1based` | Position in the equal-retention sample, starting at 1. A blank excludes the pulse from this comparison. |
| `frozen_role` | Gamma calibration (`C1`), gamma check (`C2`), mixed target (`T`) or `unused` for the fixed-threshold comparison |
| `random_control` | Pseudorandom control score for PuBe, blank for Texas A&M |

Match each pulse by file name and data row. For equal retention, sort the included rows within each archive by `quota_order_1based`. For fixed thresholds, select by `frozen_role` independently of the quota order. Texas A&M file names reveal the reference class. Keep that information out of the scores and use target labels only after computing both methods' decisions.

## Which discriminator would you keep?

Run `python examples/paper_counts.py` with the full package installed. The example calculates the three choices in the PuBe decision table from paired counts. It then shows the measured reference counts for the same 5,675 pulses. The FOM values and revealed counts are summaries from the paper. The program uses neither of them to decide.

At 5% nominal leakage and a 3 percentage point drift allowance, keep CI to retain more neutrons. At 1% and 10% the comparison remains unresolved. The larger FOM belongs to GRU-CI at all three settings.

## Reproduce the 5% PuBe comparison

With the full extra installed, run from the repository root.

```sh
pare counts --target 5675 129 749 --control 1894 34 32 --family-size 12 --drift 0 0.03 0.07 --out reports/pube
```

The triples are the total event count, B-only passes and A-only passes after calibration. A is charge integration and B is GRU–CI. The comparison belongs to a family of 12. The target and held-out gamma sample are disjoint subsets of the same acquisition. The observed net difference is 129 − 749 = −620 accepted pulses of both species. Revealing the reference labels later gave a change of −614 neutrons in this particular sample.

The procedure gives a DTM of **6.83 percentage points**. With a 3-point differential gamma drift allowance, the simultaneous 95% population interval is about **[−1,473, −403] neutrons per 10,000 entrants**. At 7 points the interval includes zero. Neither the observed reference labels nor the target neutron fraction are inputs.

## A positive excess can remain unresolved

```sh
pare counts --target 947 63 19 --control 1550 20 10 --family-size 6 --drift 0 0.03
```

In the 5,000-record prefix check on the Lund EJ305 middle charge band, B accepts 44 additional mixed pulses at the nominal 1% gate. At zero assumed drift the neutron gain interval is approximately [−162, 950] per 10,000 entrants. DTM is zero.

## Limit a loss even with no resolved direction

~~~sh
pare counts --target 2155315 15 234 --control 441234 22715 22784 --family-size 9 --drift 0 0.03 2
~~~

The frozen network and charge integration disagreed on 249 NE213A pulses at 1% nominal leakage in the lowest band. Even at the maximum drift allowance, the paired target counts limit the gain to approximately [−1.33, 0.15] neutrons per 10,000 entrants. The interval includes zero. The data exclude a loss of two per 10,000 under the stated sampling model.

## Replay both supplemental tables

~~~sh
python examples/replay_frozen_cuts.py
~~~

The example reads 42 pairs of target and check counts from the [accompanying CSV](../examples/frozen_gates.csv). It recomputes the binomial intervals at zero and three percentage points of drift and the drift tolerance margin. The API uses fractions (0.03 means 3 percentage points). A difference of two leakage rates can move from −1 to +1, so the maximum drift allowance is 2. The printed margin uses percentage points and intervals use neutrons per 10,000 target pulses. Each row retains the original family size, including controls.

## What the examples reproduce

The aggregate commands reproduce inference from frozen discordances. They do not reconstruct waveforms or recalibrate thresholds. The tutorial scores are synthetic. The frozen gate table contains aggregate experimental counts. This repository contains no original detector records. For the equal-retention calculations, the tests enumerate every binary labeling in small pools, including score ties, and compare the computed extrema with the theoretical bounds.
