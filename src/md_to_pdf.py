#!/usr/bin/env python3
"""Render a Markdown file to a print-quality PDF via headless Chrome.

Usage:  python src/md_to_pdf.py docs/reading_pack.md docs/reading_pack.pdf
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import markdown

CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

CSS = """
@page { size: A4; margin: 18mm 16mm 20mm 16mm; }
@page { @bottom-center { content: counter(page); } }

html { -webkit-print-color-adjust: exact; print-color-adjust: exact; }
body {
  font-family: "Charter", "Georgia", "Times New Roman", serif;
  font-size: 10.2pt; line-height: 1.5; color: #1a1a1a;
  max-width: 100%; margin: 0;
}

h1 {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 19pt; font-weight: 700; letter-spacing: -0.015em;
  margin: 0 0 0.6em; padding-bottom: 0.3em;
  border-bottom: 2.5px solid #1a1a1a;
  page-break-before: always; page-break-after: avoid;
}
h1:first-of-type { page-break-before: avoid; }

h2 {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 13.5pt; font-weight: 700; color: #111;
  margin: 1.5em 0 0.45em; page-break-after: avoid;
}
h3 {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 11pt; font-weight: 600; color: #333;
  margin: 1.2em 0 0.35em; page-break-after: avoid;
}

p { margin: 0 0 0.65em; orphans: 2; widows: 2; }
strong { font-weight: 700; color: #000; }
em { font-style: italic; }

a { color: #1a4d7a; text-decoration: none; }

ul, ol { margin: 0 0 0.7em; padding-left: 1.3em; }
li { margin-bottom: 0.3em; }

table {
  border-collapse: collapse; width: 100%;
  margin: 0.8em 0 1.1em; font-size: 8.8pt;
  page-break-inside: avoid;
  font-family: "Helvetica Neue", Arial, sans-serif;
}
th {
  background: #f0f0ee; text-align: left; font-weight: 700;
  padding: 5px 7px; border-bottom: 1.5px solid #999; font-size: 8.5pt;
}
td { padding: 4px 7px; border-bottom: 0.5px solid #ddd; vertical-align: top; }
tr:nth-child(even) td { background: #fafaf9; }

code {
  font-family: "SF Mono", Menlo, Consolas, monospace;
  font-size: 0.86em; background: #f2f2f0;
  padding: 1px 4px; border-radius: 2px; color: #1a1a1a;
}
pre {
  background: #f7f7f5; border-left: 3px solid #bbb;
  padding: 9px 12px; overflow-x: auto; font-size: 8.4pt;
  page-break-inside: avoid; border-radius: 2px;
}
pre code { background: none; padding: 0; }

blockquote {
  margin: 0.8em 0; padding: 0.4em 0 0.4em 1em;
  border-left: 3px solid #ccc; color: #444; font-style: italic;
}

hr { border: none; border-top: 0.5px solid #ccc; margin: 1.6em 0; }

/* Title block: the text before the first PART heading */
.titleblock {
  margin-bottom: 1.5em; padding-bottom: 1em;
  border-bottom: 0.5px solid #ccc;
}
"""

HTML = """<!doctype html>
<html><head><meta charset="utf-8"><title>{title}</title>
<style>{css}</style></head><body>{body}</body></html>"""


def main() -> int:
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    src, dst = Path(sys.argv[1]), Path(sys.argv[2])
    if not src.is_file():
        print(f"no such file: {src}")
        return 1
    if not Path(CHROME).exists():
        print(f"Chrome not found at {CHROME}")
        return 1

    body = markdown.markdown(
        src.read_text(encoding="utf-8"),
        extensions=["tables", "fenced_code", "attr_list", "sane_lists", "md_in_html"],
    )
    html = HTML.format(title=src.stem.replace("_", " "), css=CSS, body=body)

    with tempfile.TemporaryDirectory() as tmp:
        page = Path(tmp) / "page.html"
        page.write_text(html, encoding="utf-8")
        dst.parent.mkdir(parents=True, exist_ok=True)
        proc = subprocess.run(
            [CHROME, "--headless", "--disable-gpu", "--no-sandbox",
             "--no-pdf-header-footer", "--virtual-time-budget=10000",
             f"--print-to-pdf={dst.resolve()}", page.as_uri()],
            capture_output=True, text=True, timeout=180,
        )
    if not dst.is_file():
        print("PDF not produced.")
        print(proc.stderr[-2000:])
        return 1
    print(f"{dst}  ({dst.stat().st_size / 1024:.0f} KB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
