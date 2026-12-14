"""Offline, script-free HTML with inline vector charts."""

import json
from html import escape
from pathlib import Path

from .report import band


def _table(head, rows):
    header = "".join(f"<th>{escape(s)}</th>" for s in head)
    body = "".join("<tr>" + "".join(f"<td>{escape(str(x))}</td>" for x in row) + "</tr>"
                   for row in rows)
    return f'<div class="scroll"><table><thead><tr>{header}</tr></thead><tbody>{body}</tbody></table></div>'


def _svg(label, h, content):
    return (f'<div class="scroll"><svg viewBox="0 0 800 {h}" role="img" '
            f'aria-label="{label}"><title>{label}</title>{content}</svg></div>')


def _text(x, y, txt, anchor="start"):
    return f'<text x="{x}" y="{y}" text-anchor="{anchor}">{escape(str(txt))}</text>'


def _bars(gates):
    content = _text(0, 18, "Quota") + _text(134, 18, "Shared") + _text(606, 18, "Exchanged", "end")
    content += _text(796, 18, "PEF", "end")
    for i, g in enumerate(gates):
        y = 31+i*34
        w = 472*g["pef"]
        content += _text(0, y+15, f"{g['m']:,} kept")
        content += f'<rect x="134" y="{y}" width="{472-w}" height="19" fill="#c6e7e1"/>'
        content += f'<rect x="{606-w}" y="{y}" width="{w}" height="19" fill="#007569"/>'
        content += _text(796, y+15, f"{g['pef']:.3%}", "end")
    return _svg("Share of each retained quota replaced", 34*len(gates)+37, content)


def _intervals(cases):
    limit = max(abs(x) for c in cases for x in c["gain_per_10000"]) or 1
    h = 36*len(cases)+44
    content = _text(0, 17, "Drift (pp)") + _text(134, 17, "Favors A")
    content += _text(588, 17, "Favors B", "end") + _text(361, 17, "0", "middle")
    content += _text(796, 17, "Δ per 10,000", "end")
    content += f'<path d="M361 24 V{h-12}" stroke="#718995" stroke-dasharray="3 3"/>'
    for i, c in enumerate(cases):
        y = 43+i*36
        l, r = [361+x/limit*222 for x in c["gain_per_10000"]]
        color = "#647c8a" if c["favors"] == "unresolved" else "#007569"
        content += _text(0, y+5, f"{100*c['drift']:g}")
        content += (f'<path d="M{l} {y} H{r} M{l} {y-7} v14 M{r} {y-7} v14" '
                    f'stroke="{color}" stroke-width="3"/>')
        content += _text(796, y+5, band(c["gain_per_10000"]), "end")
    return _svg("Conditional outer intervals for the neutron gain", h, content)


def _num(x):
    return "undefined" if x is None else f"{x:.5g}"


def _retention(r):
    gates = r["gates"]
    body = (f'<p class="muted">{r["n"]:,} paired pulses · Pearson {_num(r["pearson"])} · '
            f'Spearman {_num(r["spearman"])}</p>')
    if r["spearman"] is None:
        body += '<p class="note warn">A score is constant. Its gate splits a tie across the entire pool.</p>'
    body += _bars(gates)
    body += _table(["Requested", "Kept", "Shared", "Exchanged", "PEF", "REB (pulses)", "REB / 10,000"],
                   [(f"{g['retention']:.3%}", g["m"], _num(g["shared"]), _num(g["exchange"]),
                     f"{g['pef']:.3%}", band(g["reb"]), band(g["reb_per_10000"])) for g in gates])
    if all(g["exchange"] == 0 for g in gates):
        body += '<p class="note">The two methods retain identical pulse weights at all listed gates.</p>'
    else:
        g = min(gates, key=lambda x: abs(x["retention"]-.5))
        body += (f'<p class="note">At a quota of {g["m"]:,}, B replaces <b>{_num(g["exchange"])}</b> '
                 f'of A’s retained pulse equivalents. The neutron count can change by at most '
                 f'<b>{_num(g["exchange"])}</b> in either direction without a composition constraint.</p>')
    if r["k"] is not None:
        body += f'<h3>Assuming {r["k"]:,} neutrons · ΔAUC {band(r["delta_auc"])}</h3>'
        body += _table(["Kept", "Fixed-k REB", "Δ efficiency", "Δ gamma leakage"],
                       [(g["m"], band(g["reb_k"]), band(g["delta_efficiency"]),
                         band(g["delta_gamma_leakage"])) for g in gates])
    if r["joint"]:
        j = r["joint"]
        body += (f'<h3>Joint REB · weights {j["coefficients"]}</h3>'
                 f'<p>Using the same pulse identities at every gate gives <b>{band(j["reb"])}</b> '
                 f'pulse equivalents for the weighted change. Combining separate bounds gives '
                 f'{band(j["separate"])}.</p>')
        if j["reb_k"]:
            body += f'<p>Fixed-k joint REB {band(j["reb_k"])}</p>'
    return body


def _gamma(r):
    c, t = r["control"], r["target"]
    label = "Precomputed counts" if r["leakage"] is None else f'{r["leakage"]:.3%} nominal leakage'
    body = f'<p>{label} · <b>DTM {r["dtm"]*100:.5g} pp</b></p>'
    if "calibration" in r:
        cuts = r["oriented_cuts"]
        cal = r["calibration"]
        body += (f'<p class="muted">C1 (n = {cal["n"]:,}) · oriented cuts A &gt; {cuts[0]!r}, '
                 f'B &gt; {cuts[1]!r} · actual leakage {cal["rate_a"]:.3%} and {cal["rate_b"]:.3%}</p>')
        if min(cal["rate_a"], cal["rate_b"]) == 0:
            body += '<p class="note warn">At least one C1 gate admits no pulses. Check sample size and tied scores.</p>'
    body += _table(["Pool", "Pulses", "B only", "A only", "Net accepted"],
                   [(name, v["n"], v["b_only"], v["a_only"], v["b_only"]-v["a_only"])
                    for name, v in (("C2 gamma", c), ("Target", t))])
    body += _intervals(r["scenarios"])
    body += _table(["Drift (pp)", "Neutron gain per 10,000", "Direction"],
                   [(f"{s['drift']*100:g}", band(s["gain_per_10000"], 6),
                     "Unresolved" if s["favors"] == "unresolved" else "Favors "+s["favors"])
                    for s in r["scenarios"]])
    if not r["dtm"]:
        body += '<p class="note">The direction remains unresolved even at zero assumed drift.</p>'
    return body


def render(report):
    from . import __version__
    css = Path(__file__).with_name("style.css").read_text(encoding="utf-8")
    cfg = report.settings
    if report.mode == "retention":
        title = "How much of the selection changes?"
        intro = ("The pulse exchange fraction (PEF) measures the share of accepted pulses replaced. "
                 "The retention exchange bound (REB) gives the largest possible neutron gain or loss "
                 "on this sample. A wide bound alone cannot tell you which method is better. "
                 "Cutoff ties share the remaining quota equally.")
        intro += (" Above half retention the maximum possible PEF falls as the quotas overlap."
                  if any(x > .5 for x in cfg["retention"]) else "")
        if cfg.get("synthetic"):
            intro = "Synthetic demonstration · 10 pulses. " + intro
    else:
        title = "Does replacement change neutron retention?"
        intro = (f"Simultaneous {1-cfg['alpha']:.3%} bounds on expected neutron gain "
                 f"(comparison family size {cfg['family_size']}). "
                 "The drift tolerance margin (DTM) is the allowance at which the interval first includes zero. "
                 "Only use a direction if you can justify a smaller shift in the gamma leakage difference "
                 "from check to target. Drift is in percentage points (pp). The analysis assumes "
                 "independent sampling and fixed thresholds.")
    blocks = []
    for r in report.results:
        names = ("Reference A", "Candidate B") if (r["a"], r["b"]) == ("A", "B") else (
            "A · " + escape(r["a"]), "B · " + escape(r["b"]))
        header = (f'<p class="eyebrow">Group · {escape(r["group"])}</p>'
                  f'<h2>{names[0]} <span>→</span> {names[1]}</h2>')
        detail = _retention(r) if report.mode == "retention" else _gamma(r)
        blocks.append("<article>"+header+detail+"</article>")
    if report.diagnostics:
        rows = []
        for group, methods in report.diagnostics.items():
            for name, stats in methods.items():
                fom, rhm = stats["fom"] or {}, stats["rhm"] or {}
                rows.append([group, name, _num(fom.get("value")),
                             *[_num(rhm.get(key, {}).get("value")) for key in ("64", "96")]])
        blocks.append("<article><h2>Score shape</h2><p>Descriptive only. Unresolved fits are undefined.</p>"
                      + _table(["Group", "Method", "FOM", "RHM 64", "RHM 96"], rows)+"</article>")
    protocol = escape(json.dumps(cfg, indent=2, ensure_ascii=False))
    return f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">
<title>PARE · {title}</title><style>{css}</style><body><main>
<header><p class="eyebrow">PARE / Pulse shape discrimination</p>
<h1>{title}</h1><p>{intro}</p><small>Signed changes follow B − A. Scores are oriented toward
the high tail before selection. Display values are rounded.</small></header>
{''.join(blocks)}
<details><summary>Analysis settings and input fingerprints</summary><pre>{protocol}</pre></details>
<footer>PARE-PSD {__version__} · Paired Analysis of Retention and Exchange</footer>
</main></body></html>"""
