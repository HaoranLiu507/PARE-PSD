"""Optional Tk front end for a single pair. It uses the same API as the CLI."""

import csv
import json
import webbrowser
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

from .api import compare_csv, demo, gamma_csv


def _grid(text):
    return [float(x) for x in text.replace(",", " ").split()]


def analyze(form):
    a, b = form["A"], form["B"]
    opts = dict(methods=[a, b], by=form["group"] or None, id_col=form["id"],
                reverse=[name for name, low in [(a, form["low_a"]), (b, form["low_b"])] if low])
    if form["gamma"]:
        if not form.get("c1") or not form.get("c2"):
            raise ValueError("Select both a calibration gamma CSV and a separate validation gamma CSV.")
        if not form["drift"].strip():
            raise ValueError("Enter a drift allowance as a fraction, e.g. 0.03 for 3 percentage points.")
        return gamma_csv(form["target"], c1=form["c1"], c2=form["c2"], **opts,
                         leakage=_grid(form["leakage"]), drift=_grid(form["drift"]))
    return compare_csv(form["target"], **opts, retention=_grid(form["retention"]),
                       k=json.loads(form["k"]) if form["k"].strip() else None,
                       contrast=_grid(form["contrast"]) or None, shape=form["shape"])


def launch():
    try:
        import tkinter as tk
        from tkinter import filedialog, messagebox, ttk
    except ImportError as exc:
        raise ValueError("Install Python with Tk support, or use pare compare directly") from exc
    try:
        window = tk.Tk()
    except tk.TclError as exc:
        raise ValueError("No Tk display. Use pare compare in a terminal.") from exc
    window.title("PARE   /   Paired pulse analysis")
    window.columnconfigure(0, weight=1)
    panel = ttk.Frame(window, padding=20)
    panel.grid(sticky="nsew")
    panel.columnconfigure(1, weight=1)
    vals, boxes = {}, {}
    pool = ThreadPoolExecutor(max_workers=1)

    def field(key, default=""):
        vals[key] = tk.StringVar(value=default)
        return vals[key]

    def toggle(key):
        vals[key] = tk.BooleanVar()
        return vals[key]

    def browse(key):
        if key == "destination":
            path = filedialog.askdirectory(title="Parent folder for a new report")
        else:
            path = filedialog.askopenfilename(title="Choose a CSV", filetypes=[("CSV", "*.csv"), ("All", "*")])
        if not path:
            return
        if key == "target":
            try:
                with open(path, encoding="utf-8-sig", newline="") as stream:
                    columns = next(csv.reader(stream, strict=True), [])
                if len(columns) < 3 or len(set(columns)) != len(columns):
                    raise ValueError("Choose a file with unique ID and score column names.")
            except (OSError, ValueError, csv.Error) as exc:
                messagebox.showerror("Cannot read header", str(exc))
                return
            for name, box in boxes.items():
                box.configure(values=([""] if name == "group" else []) + columns)
                vals[name].set("event_id" if name == "id" and "event_id" in columns else "")
            vals["low_a"].set(False)
            vals["low_b"].set(False)
        vals[key].set(path)

    def picker(parent, row, key, label, default=""):
        ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w")
        ttk.Entry(parent, textvariable=field(key, default), state="readonly", width=42).grid(
            row=row, column=1, sticky="ew", padx=10, pady=5)
        ttk.Button(parent, text="Choose…", command=lambda: browse(key)).grid(row=row, column=2)

    def entry(parent, row, key, label, default=""):
        ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w")
        ttk.Entry(parent, textvariable=field(key, default), width=32).grid(
            row=row, column=1, sticky="ew", padx=10, pady=4)

    ttk.Label(panel, text="PARE   /   Compare two PSD algorithms", font=("Arial", 15, "bold")).grid(
        row=0, columnspan=3, sticky="w")
    ttk.Label(panel, text="One pulse per row. Select the reference A and replacement B.").grid(
        row=1, columnspan=3, sticky="w", pady=(2, 12))
    picker(panel, 2, "target", "Target CSV")
    for row, (key, label) in enumerate([("id", "Event ID"), ("A", "Reference A"),
                                       ("B", "Candidate B"), ("group", "Group (optional)")], 3):
        ttk.Label(panel, text=label).grid(row=row, column=0, sticky="w")
        boxes[key] = ttk.Combobox(panel, state="readonly", textvariable=field(key))
        boxes[key].grid(row=row, column=1, padx=10, pady=4, sticky="ew")
        if key in ("A", "B"):
            ttk.Checkbutton(panel, text="Low = neutron", variable=toggle("low_"+key.lower())).grid(
                row=row, column=2, sticky="w")
    tabs = ttk.Notebook(panel)
    tabs.grid(row=7, columnspan=3, sticky="ew", pady=12)
    basic, anchored = [ttk.Frame(tabs, padding=10) for _ in range(2)]
    for tab, title in ((basic, " Equal retention "), (anchored, " Gamma controls ")):
        tab.columnconfigure(1, weight=1)
        tabs.add(tab, text=title)
    entry(basic, 0, "retention", "Retention fractions", "0.5")
    entry(basic, 1, "contrast", "Joint weights (optional)")
    entry(basic, 2, "k", "Neutron count (optional)")
    ttk.Checkbutton(basic, text="Include descriptive FOM and RHM (SciPy)", variable=toggle("shape")).grid(
        row=3, columnspan=3, sticky="w", pady=4)
    ttk.Label(basic, text="Example: 0.5 0.7 with weights -1 1 compares the two retention gates.").grid(
        row=4, columnspan=3, sticky="w")
    picker(anchored, 0, "c1", "Calibration gamma")
    picker(anchored, 1, "c2", "Validation gamma")
    entry(anchored, 2, "leakage", "Nominal leakage", "0.05")
    entry(anchored, 3, "drift", "Drift allowances")
    ttk.Label(anchored, text="Use disjoint IDs. Supply external drift bounds as fractions (0.03 = 3 pp).").grid(
        row=4, columnspan=3, sticky="w")
    picker(panel, 8, "destination", "Save under", str(Path.home()))
    status = tk.StringVar(value="Reports are saved in a new local folder. No files are uploaded.")
    ttk.Label(panel, textvariable=status, wraplength=510).grid(row=9, columnspan=3, sticky="w", pady=8)

    def run(synthetic=False):
        form = {key: value.get() for key, value in vals.items()}
        form["gamma"] = tabs.index("current") == 1
        if not synthetic and not all(form[x] for x in ("target", "id", "A", "B")):
            messagebox.showerror("Missing input", "Select a CSV, event ID and two score columns.")
            return
        destination = Path(form["destination"])/datetime.now().strftime("pare-report-%Y%m%d-%H%M%S-%f")
        for btn in buttons:
            btn.configure(state="disabled")
        status.set("Computing the paired comparison…")
        future = pool.submit(lambda: (demo() if synthetic else analyze(form)).save(destination))

        def finish():
            if not future.done():
                window.after(120, finish)
                return
            for btn in buttons:
                btn.configure(state="normal")
            if future.exception():
                status.set("Check the inputs and try again.")
                messagebox.showerror("Unable to compare", str(future.exception()))
                return
            path = future.result()
            status.set(f"Saved to {path}")
            webbrowser.open(path.as_uri())

        window.after(120, finish)

    buttons = (ttk.Button(panel, text="Try demo", command=lambda: run(True)),
               ttk.Button(panel, text="Create report", command=run))
    buttons[0].grid(row=10, column=0, sticky="w")
    buttons[1].grid(row=10, column=2, sticky="e")
    window.mainloop()
    pool.shutdown(wait=False)
    return 0
