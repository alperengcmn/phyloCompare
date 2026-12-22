# Contributing

## Setup

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
python -m pip install -e ".[dev]"
```

## Before opening a pull request

```bash
ruff check .
ruff format --check .
mypy phylocompare
pytest --cov=phylocompare --cov-report=term-missing
python scripts/cross_validate.py 300
```

`make check` runs the first four. All of them must pass; CI repeats them.

## Rules for scientific code

1. **New metrics need a source.** Cite the publication that defines the metric in the module
   docstring, `docs/metrics.md` and `phylocompare/method_text.py`. If you devise one yourself,
   say so in its name and documentation.
2. **Expected values are derived, not copied from output.** Add a small tree to
   `data/validation/cases.json` with the derivation in `why`.
3. **No silent decisions.** Pruning, rooting, rescaling and imputation have to be requested by
   the user and must appear in the report.
4. **Undefined is `None`, not 0.** Return a reason together with it.
5. **Keep the layers apart.** Analysis modules do not import plotting, reporting or CLI code.

## Reporting a bug

Include the version (`phylocompare --version`), the command, the full message and the smallest
tree that shows the problem.
