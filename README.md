# PARE-PSD

[Quick start](#try-it-in-a-minute) · [User guide and API](docs/guide.md) · [Methods](docs/methods.md) · [Paper examples](docs/paper.md)

**Which pulses change when you switch neutron–gamma discrimination algorithms?**

PARE (Paired Analysis of Retention and Exchange) compares two or more pulse shape discrimination (PSD) scores on the **same pulses**. Start with a CSV, choose the fraction to retain, and open a local report. You need neither particle labels nor raw waveforms for this analysis.

![At half retention A accepts p01 through p05 and B replaces p05 with p08. Four pulses remain in common.](docs/exchange.svg)

Both algorithms keep five pulses. Candidate B replaces p05 with p08. The **pulse exchange fraction (PEF)** is 1/5, or 20%. The **retention exchange bound (REB)** is [−1, 1] neutron. B could lose a neutron, gain one or leave the count unchanged. A wide bound alone gives no reason to reject B.

| What you have | Command | What you can learn |
|---|---|---|
| Paired scores on one mixed sample | `compare` | How many candidates change and how large a neutron gain or loss is possible at the same selection size |
| Paired scores on a mixed sample and two separate gamma samples | `gamma` | Which method retains more neutrons in expectation, if the gamma leakage difference is stable enough |
| Paired acceptance counts at fixed thresholds | [`counts`](docs/paper.md) | The same directional comparison without exporting individual scores |

All signed changes are **candidate B minus reference A**. The last two commands require the [full installation](#install-for-repeated-use).

## Try it in a minute

Download and extract the project. Open a terminal in the folder containing this README. With Python 3.9 or later, run the demo without installing anything else. On systems where Python 3 is called `python3`, use that command in place of `python`.

```sh
python -m pare_psd demo --out reports/demo
```

Open `reports/demo/index.html`. For **Original → Candidate**, find the row where each method keeps five pulses. Look for **PEF 20.000%** and **REB [−1, 1]**. The report includes two other pairs. Each output folder also contains CSV and JSON results. Choose a fresh output folder on repeat runs to protect earlier reports.

Prefer a desktop window? Run the following command with a Python installation that includes Tk.

```sh
python -m pare_psd gui
```

Choose **Try demo** or select a target CSV, its event ID column, reference A and candidate B. Tick **Low = neutron** only for scores with reversed polarity. Click **Create report**. Reports open in your browser and work offline. All analysis stays on your computer.

## Use your own scores

Start with the [ten-pulse CSV](examples/scores.csv). Replace its rows with your own scores, one pulse per row. Use a unique `event_id` and two numeric columns. Join separate files by ID before exporting. The default is **higher = more neutron-like**. Add `--reverse Candidate` if lower candidate scores indicate neutrons.

Run the example, then substitute your file path and column names. Set `--retention 0.5` to keep half of the input pulses under each method.

```sh
python -m pare_psd compare examples/scores.csv --methods Original Candidate --retention 0.5 --out reports/pair
```

To compare the change in neutron count at 70% retention with the change at 50%, supply both fractions and subtract the first result from the second.

```sh
python -m pare_psd compare examples/scores.csv --methods Original Candidate --retention 0.5 0.7 --contrast -1 1 --out reports/example
```

At both gates, p08 replaces p05. The label of each pulse stays the same across gates, so the **change in the replacement effect** is exactly zero. Open `joint.csv` to see why separate bounds of ±1 combine to a joint bound of zero here.

| Question | What to use | Interpretation |
|---|---|---|
| How much of the accepted sample changes? | Pulse exchange fraction (PEF) | Share of the retained quota replaced, including fractional ties |
| How many neutrons could I gain or lose? | Retention exchange bound (REB) | Sharp finite-pool endpoints, in pulse equivalents or per 10,000 entrants |
| Does the effect change across gates? | Joint REB | Bounds on a weighted contrast with the same labels across cuts |
| I know the neutron total, but not individual labels | `--k 4` | Fixed-composition REB and bounds on changes in efficiency, gamma leakage and AUC |
| I have separate gamma controls | `gamma` | Conditional gain interval and drift tolerance margin (DTM) |
| How do the score distributions compare? | Correlations and optional `--shape` | Pearson, Spearman and descriptive FOM and RHM diagnostics |

## Install for repeated use

From the project root, create a virtual environment with `python -m venv .venv`. Activate it with `.\.venv\Scripts\Activate.ps1` in Windows PowerShell or `source .venv/bin/activate` on macOS and Linux. Choose **one** installation.

```sh
python -m pip install .
# Or include SciPy and NumPy for gamma controls and score-shape diagnostics
python -m pip install ".[full]"
```

After installation, `pare` is shorthand for `python -m pare_psd`. Run `pare --help` for all commands.

### Python and notebooks

```python
import pare_psd as pare

a = [10, 9, 8, 7, 6, 5, 4, 3, 2, 1]
b = [10, 9, 7, 6, 3, 5, 4, 8, 2, 1]
report = pare.compare(a, b, retention=0.5)
gate = report.results[0]["gates"][0]
print(gate["pef"], gate["reb"])  # 0.2 [-1.0, 1.0]
print(report.summary())
report.save("reports/first-pair")
```

For a wide CSV, pass a list of method names. PARE compares all pairs in the listed order within each group.

```python
import pare_psd as pare

panel = pare.compare_csv("examples/scores.csv", ["Original", "Candidate", "Cubed"],
                         retention=[0.3, 0.5, 0.7])
for r in panel.results:
    print(r["a"], r["b"], r["gates"][1]["pef"])
```

### Frozen gamma thresholds

With the full installation, try three synthetic samples. PARE sets each method's threshold on calibration gammas (C1), checks the difference in leakage rates on fresh gammas (C2) and applies the same thresholds to the mixed target. All three samples must be disjoint. Supply an **external** allowance for how far the leakage difference could shift from C2 to the target.

```sh
python examples/generate_controls.py data/example
pare gamma data/example/target.csv --c1 data/example/c1.csv --c2 data/example/c2.csv --methods Original Candidate --leakage 0.01 0.05 --drift 0 0.03 0.20 --out reports/gamma
```

At both leakage settings the example favors B at 0 and 3 percentage points of allowed drift. At 20 points the choice is unresolved. The **drift tolerance margin (DTM)** is the allowance at which the gain interval first includes zero. A directional result requires a credible allowance strictly below the DTM. The DTM does not estimate the actual drift.

## Guides

- [Workflows and API](docs/guide.md) · groups, score direction, event-level inspection, controls, outputs and troubleshooting
- [Mathematics and assumptions](docs/methods.md) · definitions, ties, sharp bounds, drift and inference
- [Paper checks](docs/paper.md) · reproduce a reported result from six aggregate counts
- [Contributing](CONTRIBUTING.md) · test commands and conventions

**Research article** · Haoran Liu, *Beyond the Figure of Merit: PARE for Label-Free Evaluation of Neutron–Gamma Pulse Shape Discrimination*. See [CITATION.cff](CITATION.cff) for software citation metadata.

## License

Copyright © 2026 Haoran Liu. PARE-PSD is licensed under the [GNU Affero General Public License, version 3 only](LICENSE) (`AGPL-3.0-only`).
