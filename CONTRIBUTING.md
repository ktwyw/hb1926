# Contributing

Corrections to the primary-source transcriptions, improvements to the Chinese, Russian, and Kazakh translations, and enhancements to the `hb1926` computational rheology package are welcome.

## Reporting translation or transcription issues

Please open a [GitHub issue](https://github.com/ktwyw/hb1926/issues) citing:
1. The edition path (e.g. `papers/kk-from-german/index.md` or `papers/en-astm/index.md`),
2. The 1926 page bracket (e.g. `[295]` or `[628]`), and
3. The proposed correction with brief rheological or philological rationale.

## Development workflow

1. Install the package with notebook and developer extras:
   ```bash
   pip install -e ".[book,dev]"
   ```
2. Edit notebook chapters in `lessons/` and worked solutions in `solution_lessons/` (never hand-edit `.ipynb` JSON directly), then rebuild and execute:
   ```bash
   python tools/build_notebooks.py
   python tools/execute_inprocess.py
   ```
3. If updating `scripts/make_tables.py` or `data/*.csv`, sync `hb1926/_data/` and regenerate the localized tables and figures:
   ```bash
   python scripts/make_tables.py
   python scripts/insert_tables.py
   python scripts/make_all_figures.py
   ```
4. Run the full verification suite before opening a pull request:
   ```bash
   ruff check .
   pytest -q
   python docs/validate.py --no-write --strict
   python tools/build_notebooks.py --check
   python tools/check_notebooks.py
   ```
