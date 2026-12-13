"""Audit all chapter and solution notebooks for Learning by Computing & GitHub CommonMark compliance.

Checks:
1. Required pedagogical sections on chapters (Learning Objectives, Physical Principles,
   Inside the Algorithm, Self-Check, Exercises) and >= 2 code cells.
2. Non-vacuous quantitative `assert ` statements in every chapter and solution.
3. Calm academic tone: zero exclamation marks `!` (excluding `!=` and `\\!`) and zero
   promotional hype words.
4. GitHub `.ipynb` CommonMark + MathJax / KaTeX rendering safety:
   - Zero `[)\\]}]_` patterns (`)_`, `}_`, `]_`) inside `$...$` or `$$...$$` (which CommonMark §6.2
     parses as left-flanking `<em>` across `$` boundaries on GitHub's native `.ipynb` viewer).
   - Full `MarkdownIt("commonmark")` parse check (when `markdown_it` is installed) verifying
     zero `<em>` / `<strong>` tags inside math spans and zero `$` inside `<em>...</em>`.
   - Zero raw Unicode en-dashes or em-dashes (`\u2013`, `\u2014`) inside `$...$` or `$$...$$`.
5. Stored execution integrity: every code cell has `execution_count`, zero saved error
   or stderr outputs, and every chapter AND solution renders >= 1 inline PNG figure.
6. Optional `--extract-pngs <dir>` dumps every embedded PNG for visual inspection.
"""
from __future__ import annotations

import argparse
import base64
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]

REQUIRED_SECTIONS = (
    "Learning Objectives",
    "Physical Principles",
    "Inside the Algorithm",
    "Self-Check",
    "Exercises",
)

PROMOTIONAL_PATTERNS = (
    r"\bastonishing\b",
    r"\bNobel-caliber\b",
    r"\bmiracles?\b",
    r"\bdead on\b",
    r"\bSubtle SDE Gem\b",
    r"\bgroundbreaking\b",
    r"\brevolutionary\b",
    r"\bbreathtaking\b",
)

_FENCE_RE = re.compile(r"```.*?```", flags=re.DOTALL)
_CODE_SPAN_RE = re.compile(r"`[^`\n]+`")
_MATH_SPAN_RE = re.compile(r"\$\$(.+?)\$\$|\$(?!\s)(.+?)(?<!\s)\$", flags=re.DOTALL)


def _src(cell: dict) -> str:
    s = cell.get("source", "")
    return "".join(s) if isinstance(s, list) else str(s)


def _check_markdown_math_safety(cells: list[dict]) -> list[str]:
    issues: list[str] = []
    try:
        from markdown_it import MarkdownIt

        md_parser = MarkdownIt("commonmark")
    except Exception:
        md_parser = None

    for idx, cell in enumerate(cells, start=1):
        if cell.get("cell_type") != "markdown":
            continue
        raw = _src(cell)
        stripped = _CODE_SPAN_RE.sub("CODE", _FENCE_RE.sub("", raw))
        for m in _MATH_SPAN_RE.finditer(stripped):
            body = m.group(1) if m.group(1) is not None else m.group(2)
            snippet = m.group(0).strip().replace("\n", " ")[:80]
            if re.search(r"[)\]}]_", body):
                issues.append(
                    f"Markdown cell {idx} has CommonMark emphasis hazard `)_`/`}}_` in math: {snippet!r}"
                )
            if re.search(r"[\u2013\u2014]", body):
                issues.append(
                    f"Markdown cell {idx} has raw Unicode dash inside math mode: {snippet!r}"
                )

        if md_parser is not None:
            html = md_parser.render(raw)
            html_no_code = re.sub(r"<(code|pre)\b[^>]*>.*?</\1>", "", html, flags=re.DOTALL)
            for em_m in re.finditer(r"<em>(.*?)</em>", html_no_code, flags=re.DOTALL):
                if "$" in em_m.group(1):
                    frag = em_m.group(0).replace("\n", " ")[:90]
                    issues.append(f"Markdown cell {idx} CommonMark `<em>` corrupts `$` math: {frag!r}")
                    break
            for math_m in _MATH_SPAN_RE.finditer(html_no_code):
                mbody = math_m.group(1) if math_m.group(1) is not None else math_m.group(2)
                if "<em>" in mbody or "</em>" in mbody:
                    frag = math_m.group(0).replace("\n", " ")[:90]
                    issues.append(f"Markdown cell {idx} CommonMark injected `<em>` inside math: {frag!r}")
                    break
    return issues


def audit_notebook(nb_path: pathlib.Path, *, extract_dir: pathlib.Path | None = None) -> list[str]:
    issues: list[str] = []
    data = json.loads(nb_path.read_text(encoding="utf-8"))
    is_sol = "solutions" in nb_path.parts or nb_path.stem.endswith("_solutions")

    cells = data.get("cells", [])
    md_text = "\n".join(_src(c) for c in cells if c.get("cell_type") == "markdown")
    code_cells = [c for c in cells if c.get("cell_type") == "code"]
    full_text = "\n".join(_src(c) for c in cells)

    if len(code_cells) < 2:
        issues.append(f"Expected >= 2 code cells, found {len(code_cells)}")
    if "assert " not in full_text:
        issues.append("Missing quantitative 'assert ' verification statement")
    if "assert True" in full_text:
        issues.append("Contains vacuous 'assert True'")

    if not is_sol:
        for sec in REQUIRED_SECTIONS:
            if sec.lower() not in md_text.lower():
                issues.append(f"Missing required section '{sec}'")

    bangs = re.findall(r"(?<!\\)!(?!=)", full_text)
    if bangs:
        issues.append(f"Found {len(bangs)} exclamation mark(s); remove '!' for calm academic tone")

    for pat in PROMOTIONAL_PATTERNS:
        m = re.search(pat, md_text, flags=re.IGNORECASE)
        if m:
            issues.append(f"Found promotional phrasing {m.group(0)!r}")

    issues.extend(_check_markdown_math_safety(cells))

    png_count = 0
    for idx, c in enumerate(code_cells, start=1):
        src_txt = _src(c).strip()
        if src_txt and c.get("execution_count") is None:
            issues.append(f"Code cell {idx} has no saved execution_count")
        for out in c.get("outputs", []):
            otype = out.get("output_type")
            if otype == "error":
                issues.append(f"Code cell {idx} has saved error: {out.get('ename')}")
            if otype == "stream" and out.get("name") == "stderr":
                txt = "".join(out.get("text", "")).strip()
                if txt:
                    issues.append(f"Code cell {idx} has saved stderr output: {txt[:120]}")
            img_b64 = out.get("data", {}).get("image/png")
            if img_b64:
                png_count += 1
                if extract_dir is not None:
                    extract_dir.mkdir(parents=True, exist_ok=True)
                    raw_b64 = "".join(img_b64) if isinstance(img_b64, list) else str(img_b64)
                    out_png = extract_dir / f"{nb_path.stem}_fig{png_count:02d}.png"
                    out_png.write_bytes(base64.b64decode(raw_b64))

    if png_count == 0:
        issues.append("Notebook has 0 rendered inline PNG figures")

    return issues


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract-pngs", type=pathlib.Path, default=None, help="Directory to dump embedded PNGs.")
    parser.add_argument(
        "--root",
        type=pathlib.Path,
        default=ROOT,
        help="Root directory containing notebooks/ and solutions/.",
    )
    args = parser.parse_args()

    base = args.root.resolve()
    targets = sorted((base / "notebooks").glob("*.ipynb")) + sorted((base / "solutions").glob("*.ipynb"))
    if len(targets) != 12:
        print(f"Expected 12 notebooks (6 chapters + 6 solutions), found {len(targets)}.", file=sys.stderr)
        return 1

    all_ok = True
    for nb_path in targets:
        issues = audit_notebook(nb_path, extract_dir=args.extract_pngs)
        rel = nb_path.relative_to(base)
        if issues:
            all_ok = False
            print(f"[FAIL] {rel}:", file=sys.stderr)
            for item in issues:
                print(f"  - {item}", file=sys.stderr)
        else:
            print(f"[PASS] {rel}")

    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
