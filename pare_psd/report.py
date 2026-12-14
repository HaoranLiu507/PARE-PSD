"""Compact, serializable PARE results and offline exports."""

import csv
import json
from pathlib import Path


def band(bounds, digits=4):
    return "[" + ", ".join(f"{x:.{digits}g}" if x else "0" for x in bounds) + "]"


def _flatten(record, prefix=""):
    for key, value in record.items():
        key = prefix + key
        if isinstance(value, dict):
            yield from _flatten(value, key+"_")
        elif value is None and key in {"delta_auc", "reb_k", "delta_efficiency", "delta_gamma_leakage"}:
            yield key+"_low", None
            yield key+"_high", None
        elif isinstance(value, list):
            if key.endswith("coefficients"):
                yield key, json.dumps(value)
            else:
                lo, hi = value
                yield key+"_low", lo
                yield key+"_high", hi
        else:
            yield key, value


def _cell(value):
    # Keep user-defined names as literal text when a CSV opens in a spreadsheet.
    if isinstance(value, str) and value.lstrip().startswith(("=", "+", "-", "@")):
        return "'" + value
    return value


def _csv(path, rows):
    rows = [dict(_flatten(row)) for row in rows]
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("x", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: _cell(v) for key, v in row.items() if v is not None})


class Report:
    """One analysis. Each entry of results describes a pair within a group."""

    def __init__(self, mode, results, settings, diagnostics=None):
        self.mode = mode
        self.results = results
        self.settings = settings
        self.diagnostics = diagnostics or {}

    def to_dict(self):
        from . import __version__
        return dict(version=__version__, mode=self.mode, direction="B_minus_A",
                    settings=self.settings, results=self.results, diagnostics=self.diagnostics)

    def summary(self):
        lines = ["PARE | " + ("Equal retention" if self.mode == "retention" else "Frozen gamma thresholds")]
        for r in self.results:
            pair = ("Reference A -> Candidate B" if (r["a"], r["b"]) == ("A", "B")
                    else f"A = {r['a']} -> B = {r['b']}")
            lines.append(f"[{r['group']}] {pair}")
            if self.mode == "retention":
                for gate in r["gates"]:
                    lines.append(f"  Keep {gate['m']}/{r['n']} | PEF {gate['pef']:.3%} | "
                                 f"REB {band(gate['reb'])} pulse equivalents")
                    if gate["reb_k"] is not None:
                        lines.append(f"    Fixed-k REB {band(gate['reb_k'])}")
                if r["joint"]:
                    lines.append(f"  Joint REB {band(r['joint']['reb'])}")
                if r["k"] is not None:
                    lines.append(f"  k = {r['k']} | delta AUC {band(r['delta_auc'])}")
            else:
                info = "Frozen" if r["leakage"] is None else f"Leakage {r['leakage']:.3%}"
                lines.append(f"  {info} | DTM {100*r['dtm']:.4g} pp")
                for s in r["scenarios"]:
                    who = "unresolved" if s["favors"] == "unresolved" else f"favors {s['favors']}"
                    lines.append(f"  Drift {100*s['drift']:g} pp | {band(s['gain_per_10000'])} "
                                 f"neutrons per 10,000 | {who}")
        for group, methods in self.diagnostics.items():
            for method, stats in methods.items():
                fom, rhm = stats["fom"] or {}, stats["rhm"] or {}
                values = [fom.get("value")] + [rhm.get(n, {}).get("value") for n in ("64", "96")]
                display = ", ".join("undefined" if v is None else f"{v:.5g}" for v in values)
                lines.append(f"[{group}] {method} | FOM, RHM64, RHM96: {display}")
        lines.append("Finite-pool bounds, not confidence intervals." if self.mode == "retention"
                     else "Conditional on the stated drift allowance and sampling assumptions.")
        return "\n".join(lines)

    def rows(self):
        """Yield one record per gate or drift scenario, suitable for a DataFrame."""
        for r in self.results:
            if self.mode == "retention":
                common = {key: val for key, val in r.items() if key not in ("gates", "joint")}
                for gate in r["gates"]:
                    yield {**common, **{k: v for k, v in gate.items() if k not in ("a", "b")},
                           "gate_a": gate["a"], "gate_b": gate["b"]}
            else:
                for scenario in r["scenarios"]:
                    yield {**{k: v for k, v in r.items() if k not in ("scenarios", "oriented_cuts")},
                           **scenario, **{k: self.settings[k] for k in ("family_size", "alpha")},
                           **dict(zip(("cut_a", "cut_b"), r.get("oriented_cuts", [])))}

    def html(self):
        """Return a self-contained HTML report for display or embedding."""
        from .render import render
        return render(self)

    def save(self, directory):
        """Create a fresh report directory and return the HTML path. Never overwrite."""
        directory = Path(directory)
        payload = json.dumps(self.to_dict(), indent=2, ensure_ascii=False, allow_nan=False)
        page = self.html()
        try:
            directory.mkdir(parents=True)
        except FileExistsError as exc:
            raise ValueError(f"{directory} already exists. Pick a new output folder.") from exc
        (directory/"results.json").write_text(payload+"\n", encoding="utf-8")
        _csv(directory/"results.csv", self.rows())
        if self.mode == "retention" and self.settings["contrast"] is not None:
            _csv(directory/"joint.csv", (dict(group=r["group"], a=r["a"], b=r["b"],
                                              k=r["k"], **r["joint"]) for r in self.results))
        path = directory/"index.html"
        path.write_text(page, encoding="utf-8")
        return path
