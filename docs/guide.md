# Working with your data

Run commands from the repository root after installation, or replace `pare` with `python -m pare_psd` from the checkout.

## Pick your comparison

- **One mixed sample**. Use `compare` even if there are no visible peaks. Each algorithm retains the same number of pulse equivalents. A flat score splits the whole pool equally and produces a warning in the HTML.
- **Three cohorts**. Use `gamma` to freeze thresholds on C1 and apply them unchanged to C2 and the target. The number accepted may differ. You need SciPy.
- **Only aggregate discordances**. Use `counts` if thresholds were already frozen. Never feed matched-quota exchange masses to this command.

## Input checklist

1. Export a UTF-8 CSV with headers. Include a stable, nonempty, unique `event_id` and one finite numeric column per algorithm. Use `--id-col pulse_id` for a different key. A run plus trigger number is often appropriate.
2. Make sure the same event has the same ID across files. Prefix local IDs with the true acquisition ID when combining runs. Adding cohort names to hide duplicates invalidates the analysis.
3. Freeze classifiers, polarity and preprocessing before comparison. Reversed columns are negated before analysis. If polarity is unknown, interpret equal-retention results only as high-score selection. Resolve polarity before drawing neutron-direction conclusions.
4. For energy or charge strata, prepare one group column using common, fixed cut points. PARE compares within groups and does not average across their compositions.
5. Use the full precision of the exported scores. Scores are parsed as binary64 numbers. Missing values, repeated IDs and mismatched field counts stop processing. File hashes check byte identity, not physical alignment.

### Join two exports by event ID

This optional example requires pandas (`python -m pip install pandas`). Supply `left.csv` with columns `event_id,CI` and `right.csv` with `event_id,Net`. The checks reject blank IDs, duplicate keys and incomplete overlap.

```python
import pandas as pd
from pare_psd import compare_csv

a = pd.read_csv("left.csv", dtype={"event_id": str}, keep_default_na=False)
b = pd.read_csv("right.csv", dtype={"event_id": str}, keep_default_na=False)
if any(frame["event_id"].str.strip().eq("").any() for frame in (a, b)):
    raise ValueError("Missing event ID")
merged = a[["event_id", "CI"]].merge(b[["event_id", "Net"]], on="event_id",
                                     how="outer", validate="one_to_one", indicator=True)
if not merged["_merge"].eq("both").all():
    raise ValueError("Methods cover different events")
merged.drop(columns="_merge").to_csv("paired.csv", index=False)
report = compare_csv("paired.csv", ["CI", "Net"])
```

### Many algorithms or energy bands

```sh
pare compare examples/bands.csv --methods CI Net Inverse --reverse Inverse --by band --retention .25 .5 .75 --out reports/panel
```

The [synthetic example](../examples/bands.csv) contains ten pulses per band. Within each band the order is CI → Net, CI → Inverse, Net → Inverse. The Inverse column equals −CI. After reversal the CI → Inverse pair should have zero exchange at every quota. The GUI handles one pair per run. Use the CLI or Python for multiple pairs.

If you have external neutron totals, pass a dictionary keyed by the exact group strings. Here we assume four neutrons in the low band and six in the high band for illustration.

```python
from pare_psd import compare_csv

report = compare_csv("examples/bands.csv", ["CI", "Net"], by="band",
                     k={"low": 4, "high": 6}, retention=[.25, .5, .75],
                     contrast=[0, -1, 1])
print(report.summary())
```

Omit `k` when unknown. Each supplied value must be an integer strictly between zero and its group size. You can repeat the analysis for alternative scenarios, clearly labeled as assumptions.

### Inspect changed pulses

```python
from pare_psd import exchange_weights

wa, wb = exchange_weights([4, 3, 3, 1], [4, 2, 3, 1], retention=.5)
for i, (x, y) in enumerate(zip(wa, wb)):
    if x != y:
        print(i, x, y, y-x)
```

The function returns two lists in input order. Positive differences enter B and negative ones leave A. Apply any direction reversal yourself before this low-level call. Arrays must already be paired by position. Indexed Series require identical unique indices.

## Gamma controls

C1 sets a separate threshold for each score and group. C2 measures the difference in gamma leakage on fresh pulses. The mixed target supplies the difference in overall acceptance. Use the same column names and score definitions in all three files. Pulses tied at a threshold are rejected. With few calibration events, a low nominal leakage may admit no gamma events in C1.

Install the full package and run `python examples/generate_controls.py data/example` once from the repository root before trying the following example. If you already generated these files in the quick start, reuse them.

```python
from pare_psd import gamma_csv

result = gamma_csv("data/example/target.csv", ["Original", "Candidate"],
                   c1="data/example/c1.csv", c2="data/example/c2.csv",
                   leakage=[.01, .05], drift=[0, .03, .20])
print(result.summary())
```

This example uses the synthetic files generated in the [quick start](../README.md). Thresholds apply to oriented scores. If a score is reversed, an oriented cut of −0.4 means the raw score must be strictly below 0.4. A drift value of 0.03 means three percentage points. Zero is a strong assumption, not a default finding.

The family size is pairs × groups × nominal leakages. Use `--family-size` only to increase it when analyzing a subset of a larger prespecified family. For example, a single comparison taken from a 12-comparison study retains `--family-size 12`. Multiple drift allowances share the same sampling event. The default family error probability is 0.05. Specify `--alpha` to change it.

## Output and Python API

| Entry point | Input |
|---|---|
| `compare(a, b, *, retention=.5, k=None, contrast=None, names=("A","B"), reverse=(), shape=False)` | Paired one-dimensional score arrays |
| `compare_csv(path, methods, *, retention=.5, k=None, contrast=None, by=None, reverse=(), id_col="event_id", shape=False)` | Wide score file |
| `gamma_csv(target, methods, *, c1, c2, leakage, drift, by=None, id_col="event_id", reverse=(), family_size=None, alpha=.05)` | Three wide score files |
| `gamma_counts(target, control, *, drift, family_size=1, alpha=.05)` | Two integer triples ordered N, B-only, A-only |
| `demo()` | Built-in synthetic scores |

Each returns a `Report`. Access `.results` for pair-level objects and `.settings` for protocol choices. For notebooks use `from IPython.display import HTML, display` and `display(HTML(report.html()))`. Convert `list(report.rows())` to a pandas DataFrame for further analysis. Bounds are two-element lists ordered lower, upper. JSON uses fractions for rates, including DTM. Multiply by 100 to get percentage points. The HTML rounds values for display.

`report.save("reports/run-01")` writes a new directory.

- **index.html** shows the complete offline comparison.
- **results.csv** has one row per pair, group and gate or drift scenario. Interval endpoints have `_low` and `_high` suffixes. Spreadsheet-sensitive names may be prefixed with an apostrophe.
- **joint.csv** appears when you supply `contrast`. Its weights follow the input gate order.
- **results.json** includes full-precision values, optional score-shape diagnostics, orientation signs and CSV fingerprints. It omits raw pulse IDs, individual scores and local file paths. Review group and method names before sharing.

## Troubleshooting

- **Missing Tk**. Use the CLI in environments without a graphical display.
- **Missing SciPy**. Install the full extra in the same environment. Equal retention and correlations work with Python alone.
- **Command not found**. Activate the environment used for installation or run `python -m pare_psd` in the project folder. On Windows you can use `.\.venv\Scripts\python.exe -m pare_psd` directly.
- **Output folder already exists**. Choose another `--out` path. PARE leaves existing reports untouched.
- **Gate rounds to zero or the whole group**. Pick a less extreme fraction or use a larger group. Two requested gates cannot round to the same quota in a group.
- **Large exchange with high correlation**. Check the pulses near the boundary with `exchange_weights`. Global association can conceal local swaps.
- **Unresolved**. The interval includes zero. More independent data can reduce sampling uncertainty. More data cannot justify a smaller drift assumption on their own.
