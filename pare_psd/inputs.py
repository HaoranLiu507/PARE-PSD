"""Input validation shared by calibration, validation and target cohorts."""

import csv
import hashlib
import io
import math
from pathlib import Path


def methods_and_signs(methods, reverse, by=None, id_col="event_id"):
    if isinstance(methods, str):
        raise ValueError("Supply a list of two or more score columns")
    methods = list(methods)
    reverse = [reverse] if isinstance(reverse, str) else list(reverse)
    names = [id_col, *methods] + ([] if by is None else [by])
    if len(methods) < 2 or any(not isinstance(x, str) or not x.strip() for x in names):
        raise ValueError("Choose at least two score columns and supply nonempty column names")
    if len(set(names)) != len(names):
        raise ValueError("Use distinct columns for IDs, groups and scores")
    if not set(reverse).issubset(methods) or len(set(reverse)) != len(reverse):
        raise ValueError("Reverse only selected methods, once per method")
    return methods, {name: -1 if name in reverse else 1 for name in methods}


def read_table(path, signs, by, id_col, seen):
    """Preserve text IDs and reject any event shared between cohorts."""
    path = Path(path)
    raw = path.read_bytes()
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    columns = reader.fieldnames or []
    if any(not s.strip() for s in columns) or len(set(columns)) != len(columns):
        raise ValueError(f"{path.name}: header names must be unique and nonempty")
    for col in [id_col, *signs] + ([by] if by else []):
        if col not in columns:
            raise ValueError(f"{path.name}: missing '{col}'. Available columns: {', '.join(columns)}")
    groups = {}
    for row in reader:
        where = f"{path.name}, line {reader.line_num}"
        if None in row or None in row.values():
            raise ValueError(f"{where}: wrong number of CSV fields")
        key = row[id_col].strip()
        if not key or key in seen:
            raise ValueError(f"{where}: blank or repeated event ID {key!r}. IDs must be unique across files.")
        seen.add(key)
        group = row[by].strip() if by else "all"
        if not group:
            raise ValueError(f"{where}: blank group")
        if group not in groups:
            groups[group] = {name: [] for name in signs}
        for name, sign in signs.items():
            try:
                score = float(row[name])
            except ValueError as exc:
                raise ValueError(f"{where}: expected a number in '{name}'") from exc
            if not math.isfinite(score):
                raise ValueError(f"{where}: nonfinite score in '{name}'")
            groups[group][name].append(sign*score)
    if not groups:
        raise ValueError(f"{path.name}: no data rows")
    return groups, hashlib.sha256(raw).hexdigest()
