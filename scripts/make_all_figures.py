"""Run every figure script in its own process, for each language; stop at the first error.
Usage: python scripts/make_all_figures.py [en zh ru kk]"""
import os
import pathlib
import subprocess
import sys

here = pathlib.Path(__file__).resolve().parent
langs = sys.argv[1:] or ["en", "zh", "ru", "kk"]
for lang in langs:
    env = dict(os.environ, HB_LANG=lang, MPLBACKEND="Agg")
    for name in [f"make_fig{i}.py" for i in range(1, 8)] + ["make_disc_fig1.py"]:
        subprocess.run([sys.executable, str(here / name)], check=True, env=env)
