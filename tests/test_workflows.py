import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from pare_psd import compare_csv, demo, gamma_csv
from pare_psd.gui import analyze


class Workflows(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.base = Path(folder.name)
        self.path = self.base / "scores.csv"
        self.path.write_text("id,A,B,C,bin\n01,1,4,3,L\n02,2,3,4,L\n"
                             "03,3,2,1,H\n04,4,1,2,H\n", encoding="utf-8-sig")

    def test_grouped(self):
        p = compare_csv(self.path, ["A", "B", "C"], reverse=["B"], id_col="id",
                        by="bin", k={"L": 1, "H": 1})
        self.assertEqual(len(p.results), 6)
        self.assertEqual(p.results[0]["gates"][0]["pef"], 0)
        self.assertNotIn("scores.csv", p.html())
        with self.assertRaises(ValueError):
            compare_csv(self.path, ["A", "B"], id_col="id", by="bin", k=1)

    def test_desktop_form(self):
        form = dict(A="A", B="B", group="", id="id", low_a=False, low_b=True, gamma=False,
                    target=self.path, k="", contrast="-1 1", retention=".25, .50", shape=False)
        self.assertEqual(analyze(form).results[0]["joint"]["reb"], [0, 0])

    def test_export_and_html(self):
        path = demo().save(self.base/"report")
        self.assertIn("PEF", path.read_text(encoding="utf-8"))
        for name, count in [("joint", 3), ("results", 9)]:
            with path.with_name(name+".csv").open(encoding="utf-8-sig") as f:
                self.assertEqual(len(list(csv.DictReader(f))), count)
        with self.assertRaises(ValueError):
            demo().save(path.parent)
        self.path.write_text("event_id,<script>,=A\nx,1,2\ny,2,1\n")
        r = compare_csv(self.path, ["<script>", "=A"])
        self.assertNotIn("<script>", r.html())
        folder = r.save(self.base/"literal").parent
        self.assertIn("'=A", (folder/"results.csv").read_text(encoding="utf-8-sig"))

    def test_bad_csv(self):
        for text in ["event_id,A,A\n", "event_id,A,B\nx,1,2\nx,2,3", "event_id,A,B\nx,,1",
                     "event_id,A,B\n,1,2", "event_id,A,B\nx,1,inf", "event_id,A,B\nx,1,2,3"]:
            self.path.write_text(text)
            with self.assertRaises(ValueError):
                compare_csv(self.path, ["A", "B"])
        self.path.write_text("event_id,A,B\nx,1,2\ny,2,1")
        with self.assertRaisesRegex(ValueError, "repeated"):
            gamma_csv(self.path, ["A", "B"], c1=self.path, c2=self.path, leakage=.1, drift=0)

    def test_cli(self):
        out = self.base / "output"
        cmd = [sys.executable, "-m", "pare_psd", "compare", str(self.path),
               "--methods", "A", "B", "--id-col", "id", "--out", str(out)]
        p = subprocess.run(cmd, capture_output=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(json.loads((out/"results.json").read_text(encoding="utf-8"))
                         ["results"][0]["gates"][0]["pef"], 1.)
        p = subprocess.run(cmd, capture_output=True)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn(b"already exists", p.stderr)
