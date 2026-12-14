"""Check the shipped examples against the user guide and paper."""

import runpy
import tempfile
import unittest
from importlib.util import find_spec
from pathlib import Path

from pare_psd import compare_csv, demo
from pare_psd.gui import analyze

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


class ReaderExamples(unittest.TestCase):
    def test_demo_matches_csv(self):
        report = compare_csv(EXAMPLES / "scores.csv", ["Original", "Candidate", "Cubed"],
                             retention=[.3, .5, .7], contrast=[0, -1, 1])
        self.assertEqual(report.results, demo().results)
        pair = report.results[0]
        self.assertEqual(pair["gates"][1]["pef"], .2)
        self.assertEqual(pair["gates"][1]["reb"], [-1, 1])
        self.assertEqual(pair["joint"]["reb"], [0, 0])

    def test_band_polarity(self):
        report = compare_csv(EXAMPLES / "bands.csv", ["CI", "Net", "Inverse"],
                             reverse=["Inverse"], by="band", retention=[.25, .5, .75],
                             k={"low": 4, "high": 6})
        self.assertEqual(len(list(report.rows())), 18)
        pairs = [r for r in report.results if (r["a"], r["b"]) == ("CI", "Inverse")]
        self.assertEqual({r["group"] for r in pairs}, {"low", "high"})
        for r in pairs:
            self.assertEqual([g["pef"] for g in r["gates"]], [0, 0, 0])

    def test_missing_gamma_inputs(self):
        form = dict(A="Original", B="Candidate", group="", id="event_id", low_a=False,
                    low_b=False, gamma=True, c1="", c2="", drift="")
        with self.assertRaisesRegex(ValueError, "calibration gamma CSV"):
            analyze(form)
        with self.assertRaisesRegex(ValueError, "drift allowance"):
            analyze(dict(form, c1="c1.csv", c2="c2.csv"))

    @unittest.skipUnless(find_spec("scipy"), "Full installation required")
    def test_gamma_example(self):
        generate = runpy.run_path(str(EXAMPLES / "generate_controls.py"))["generate"]
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "controls"
            generate(folder)
            report = analyze(dict(A="Original", B="Candidate", group="", id="event_id",
                                  low_a=False, low_b=False, gamma=True, c1=folder / "c1.csv",
                                  c2=folder / "c2.csv", target=folder / "target.csv",
                                  leakage="0.01 0.05", drift="0, 0.03, 0.20"))
            self.assertEqual(len(report.results), 2)
            for row in report.results:
                self.assertEqual([s["favors"] for s in row["scenarios"]], ["B", "B", "unresolved"])

    @unittest.skipUnless(find_spec("scipy"), "Full installation required")
    def test_supplementary_tables(self):
        replay = runpy.run_path(str(EXAMPLES / "replay_frozen_cuts.py"))["replay"]
        self.assertEqual(len(list(replay(EXAMPLES / "frozen_gates.csv"))), 42)
