"""Deterministic builder for the 6 Herschel & Bulkley (1926) chapters and 6 worked solutions.

Usage:
    python tools/build_notebooks.py           # build all 12 .ipynb files (unexecuted)
    python tools/build_notebooks.py --check   # verify .ipynb cell sources match generators
"""
from __future__ import annotations

import argparse
import importlib.util
import pathlib
import sys

import nbformat
from nbformat.v4 import new_code_cell, new_markdown_cell, new_notebook

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

TARGETS: list[tuple[pathlib.Path, pathlib.Path]] = [
    (ROOT / "lessons" / "01_tables_and_checks.py", ROOT / "notebooks" / "01_tables_and_checks.ipynb"),
    (ROOT / "lessons" / "02_dryden_footnote.py", ROOT / "notebooks" / "02_dryden_footnote.ipynb"),
    (ROOT / "lessons" / "03_modern_replot.py", ROOT / "notebooks" / "03_modern_replot.ipynb"),
    (ROOT / "lessons" / "04_vocabulary.py", ROOT / "notebooks" / "04_vocabulary.ipynb"),
    (
        ROOT / "lessons" / "05_herschel_bulkley_capillary_law.py",
        ROOT / "notebooks" / "05_herschel_bulkley_capillary_law.ipynb",
    ),
    (
        ROOT / "lessons" / "06_efflux_and_viscoplastic_pde.py",
        ROOT / "notebooks" / "06_efflux_and_viscoplastic_pde.ipynb",
    ),
    (ROOT / "solution_lessons" / "01_solutions.py", ROOT / "solutions" / "01_solutions.ipynb"),
    (ROOT / "solution_lessons" / "02_solutions.py", ROOT / "solutions" / "02_solutions.ipynb"),
    (ROOT / "solution_lessons" / "03_solutions.py", ROOT / "solutions" / "03_solutions.ipynb"),
    (ROOT / "solution_lessons" / "04_solutions.py", ROOT / "solutions" / "04_solutions.ipynb"),
    (ROOT / "solution_lessons" / "05_solutions.py", ROOT / "solutions" / "05_solutions.ipynb"),
    (ROOT / "solution_lessons" / "06_solutions.py", ROOT / "solutions" / "06_solutions.ipynb"),
]


def _load_cells(py_path: pathlib.Path) -> list[tuple[str, str]]:
    spec = importlib.util.spec_from_file_location(f"_lesson_{py_path.stem}", py_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to load generator {py_path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    cells = getattr(mod, "CELLS", None)
    if not isinstance(cells, list) or not cells:
        raise ValueError(f"{py_path} must define a non-empty list CELLS.")
    return cells


def _make_nb(stem: str, cells: list[tuple[str, str]]) -> nbformat.NotebookNode:
    nb_cells = []
    for idx, (kind, src) in enumerate(cells, start=1):
        cid = f"{stem.replace('_', '-')}-{idx:02d}"
        norm_src = src.rstrip() + "\n"
        if kind == "markdown":
            c = new_markdown_cell(norm_src)
        elif kind == "code":
            c = new_code_cell(norm_src)
        else:
            raise ValueError(f"Unknown cell kind {kind!r} in {stem}")
        c["id"] = cid
        nb_cells.append(c)

    nb = new_notebook(
        cells=nb_cells,
        metadata={
            "kernelspec": {
                "display_name": "Python 3",
                "language": "python",
                "name": "python3",
            },
            "language_info": {
                "name": "python",
                "pygments_lexer": "ipython3",
            },
        },
    )
    return nb


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify cell sources without overwriting outputs.")
    parser.add_argument("--only", nargs="*", default=None, help="Optional stem substrings to filter targets.")
    args = parser.parse_args()

    mismatches: list[str] = []
    for py_path, ipynb_path in TARGETS:
        if args.only and not any(tok in py_path.stem or tok in ipynb_path.stem for tok in args.only):
            continue
        cells = _load_cells(py_path)
        expected_nb = _make_nb(ipynb_path.stem, cells)

        if args.check:
            if not ipynb_path.is_file():
                mismatches.append(f"Missing notebook: {ipynb_path.relative_to(ROOT)}")
                continue
            actual_nb = nbformat.read(ipynb_path, as_version=4)
            if len(actual_nb.cells) != len(expected_nb.cells):
                mismatches.append(
                    f"{ipynb_path.relative_to(ROOT)}: cell count {len(actual_nb.cells)} != {len(expected_nb.cells)}"
                )
                continue
            for idx, (ac, ec) in enumerate(zip(actual_nb.cells, expected_nb.cells), start=1):
                if ac.cell_type != ec.cell_type or ac.source.strip() != ec.source.strip():
                    mismatches.append(f"{ipynb_path.relative_to(ROOT)} cell {idx} source out of sync with {py_path.name}")
                    break
        else:
            ipynb_path.parent.mkdir(parents=True, exist_ok=True)
            nbformat.write(expected_nb, ipynb_path)
            print(f"Built {ipynb_path.relative_to(ROOT)} ({len(cells)} cells)")

    if args.check:
        if mismatches:
            for msg in mismatches:
                print(f"[OUT-OF-SYNC] {msg}", file=sys.stderr)
            return 1
        print(f"All {len(TARGETS)} notebooks are 100% in sync with lesson generators.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
