"""Fill Tables I-IV of the German paper into every page that prints them, from papers/_tables/<lang>/.
A table is the body of a MyST {table} directive whose label is kz-table1 ... kz-table4; the body is
replaced each time, so the script can be re-run after scripts/make_tables.py.
Usage: python scripts/make_tables.py && python scripts/insert_tables.py"""
import pathlib, re

ROOT = pathlib.Path(__file__).resolve().parents[1]
PAT = re.compile(r"(:::\{table\}[^\n]*\n:label: [\w-]*table(\d)\n:align: center\n\n)((?:\|[^\n]*\n)+\|[^\n]*)(\n(?:\n.*?)?\n:::)", re.S)

for page in sorted((ROOT / "papers").glob("*-from-german/index.md")):
    lang = page.parent.name.split("-")[0]
    text = page.read_text(encoding="utf8")
    def fill(m):
        table = (ROOT / "papers" / "_tables" / lang / f"table{m.group(2)}.md").read_text(encoding="utf8").strip()
        return m.group(1) + table + m.group(4)
    new, n = PAT.subn(fill, text)
    page.write_text(new, encoding="utf8")
    print(f"{page.relative_to(ROOT)}: {n} tables ({lang})")
