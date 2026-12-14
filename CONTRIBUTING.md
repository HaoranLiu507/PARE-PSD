# Contributing

Start with a small synthetic example showing what you expected, what happened and the installed version (`pare --version`). Remove identifying information and do not attach private measurements.

```sh
python -m pip install -e ".[full]"
python -m unittest discover -s tests -v
python examples/paper_counts.py
```

Core tests also run without SciPy. Use `python -m pare_psd demo` to check the source checkout. To test the installed distribution, run from outside the repository.

Changes to numerical methods should include a hand calculation or exhaustive small example and documentation of assumptions, units, the B-minus-A convention, ties and missing values. Keep the basic workflow usable with the standard library. Keep raw inputs out of generated reports and avoid network calls.
