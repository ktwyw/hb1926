"""Execute all chapter and solution notebooks in fresh Jupyter kernels via nbclient.

Fails if any cell raises an exception or emits stderr warnings.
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


def execute_notebook(nb_path: pathlib.Path, *, timeout: int = 180) -> None:
    nb = nbformat.read(nb_path, as_version=4)
    os.environ.pop("MPLBACKEND", None)
    client = NotebookClient(
        nb,
        timeout=timeout,
        kernel_name="python3",
        resources={"metadata": {"path": str(nb_path.parent)}},
    )
    client.execute()

    # Check for stderr warnings in executed outputs
    stderr_msgs: list[str] = []
    for idx, cell in enumerate(nb.cells, start=1):
        if cell.cell_type != "code":
            continue
        for out in cell.get("outputs", []):
            if out.get("output_type") == "stream" and out.get("name") == "stderr":
                txt = "".join(out.get("text", "")).strip()
                if txt:
                    stderr_msgs.append(f"Cell {idx} stderr:\n{txt}")

    nbformat.write(nb, nb_path)
    if stderr_msgs:
        joined = "\n".join(stderr_msgs)
        raise RuntimeError(f"{nb_path.relative_to(ROOT)} emitted stderr warnings:\n{joined}")
    print(f"Executed {nb_path.relative_to(ROOT)} cleanly (0 errors, 0 stderr warnings).")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("notebooks", nargs="*", type=pathlib.Path, help="Specific .ipynb files to execute.")
    args = parser.parse_args()

    if args.notebooks:
        targets = [p.resolve() for p in args.notebooks]
    else:
        targets = sorted((ROOT / "notebooks").glob("*.ipynb")) + sorted((ROOT / "solutions").glob("*.ipynb"))

    if not targets:
        print("No notebooks found to execute.", file=sys.stderr)
        return 1

    for nb_path in targets:
        execute_notebook(nb_path)
    print(f"Successfully executed all {len(targets)} notebooks.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
