"""Execute chapter and solution notebooks in fresh Jupyter kernels via nbclient.

Fails if any cell raises an exception or emits stderr warnings. Supports
``--output-dir`` so CI can freshly execute into a disposable directory without
mutating tracked files in the checkout.
"""
from __future__ import annotations

import argparse
import os
import pathlib
import sys
import warnings

import nbformat
from nbclient import NotebookClient

warnings.filterwarnings("ignore", category=RuntimeWarning, module="zmq")

ROOT = pathlib.Path(__file__).resolve().parents[1]


def execute_notebook(
    nb_path: pathlib.Path,
    *,
    timeout: int = 180,
    out_path: pathlib.Path | None = None,
) -> None:
    nb = nbformat.read(nb_path, as_version=4)
    os.environ.pop("MPLBACKEND", None)
    client = NotebookClient(
        nb,
        timeout=timeout,
        kernel_name="python3",
        resources={"metadata": {"path": str(nb_path.parent)}},
    )
    client.execute()

    stderr_msgs: list[str] = []
    for idx, cell in enumerate(nb.cells, start=1):
        if cell.cell_type != "code":
            continue
        for out in cell.get("outputs", []):
            if out.get("output_type") == "stream" and out.get("name") == "stderr":
                txt = "".join(out.get("text", "")).strip()
                if txt:
                    stderr_msgs.append(f"Cell {idx} stderr:\n{txt}")

    dest = nb_path if out_path is None else out_path
    dest.parent.mkdir(parents=True, exist_ok=True)
    nbformat.write(nb, dest)
    rel_disp = nb_path.relative_to(ROOT) if nb_path.is_relative_to(ROOT) else nb_path
    if stderr_msgs:
        joined = "\n".join(stderr_msgs)
        raise RuntimeError(f"{rel_disp} emitted stderr warnings:\n{joined}")
    print(f"Executed {rel_disp} cleanly (0 errors, 0 stderr warnings).")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("notebooks", nargs="*", type=pathlib.Path, help="Specific .ipynb files to execute.")
    parser.add_argument(
        "--output-dir",
        type=pathlib.Path,
        default=None,
        help="Optional directory to write executed .ipynb files without modifying tracked sources.",
    )
    args = parser.parse_args()

    if args.notebooks:
        targets = [p.resolve() for p in args.notebooks]
    else:
        targets = sorted((ROOT / "notebooks").glob("*.ipynb")) + sorted((ROOT / "solutions").glob("*.ipynb"))

    if not targets:
        print("No notebooks found to execute.", file=sys.stderr)
        return 1

    for nb_path in targets:
        if args.output_dir is not None:
            rel = nb_path.relative_to(ROOT) if nb_path.is_relative_to(ROOT) else pathlib.Path(nb_path.name)
            dest = args.output_dir.resolve() / rel
        else:
            dest = None
        execute_notebook(nb_path, out_path=dest)
    print(f"Successfully executed all {len(targets)} notebooks.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
