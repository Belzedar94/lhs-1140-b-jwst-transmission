#!/usr/bin/env python3
"""Typeset the release's three-page Markdown research note offline with a local Chromium browser."""

import base64
import html
import re
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
from render_figures import ROOT, local_browser


def inline(text):
    text = html.escape(text)
    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r'<a href="\2">\1</a>', text)
    text = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", text)
    return re.sub(r"\*([^*]+)\*", r"<em>\1</em>", text)


def typeset(source):
    """Render the restricted Markdown constructs used in the release manuscripts."""
    blocks = []
    for para in source.strip().split("\n\n"):
        if para.startswith("# "):
            blocks.append("<h1>" + inline(para[2:]) + "</h1>")
        elif para.startswith("## "):
            blocks.append("<h2>" + inline(para[3:]) + "</h2>")
        elif para.startswith("|"):
            rows = [
                [x.strip() for x in line.strip("|").split("|")]
                for line in para.splitlines()
            ]
            th = "".join("<th>" + inline(x) + "</th>" for x in rows[0])
            body = "".join(
                "<tr>" + "".join("<td>" + inline(x) + "</td>" for x in row) + "</tr>"
                for row in rows[2:]
            )
            blocks.append(
                "<table><thead><tr>"
                + th
                + "</tr></thead><tbody>"
                + body
                + "</tbody></table>"
            )
        elif para.startswith("!["):
            match = re.fullmatch(r"!\[([^\]]+)\]\(([^)]+)\)", para)
            asset = (ROOT / match[2]).read_bytes()
            blocks.append(
                '<img alt="'
                + html.escape(match[1])
                + '" src="data:image/png;base64,'
                + base64.b64encode(asset).decode("ascii")
                + '">'
            )
        elif para.startswith("~~~"):
            blocks.append(
                "<pre>" + html.escape("\n".join(para.splitlines()[1:-1])) + "</pre>"
            )
        elif para.startswith("<!-- page"):
            blocks.append('<hr class="break">')
        else:
            blocks.append("<p>" + inline(para).replace("  \n", "<br>") + "</p>")
    return "\n".join(blocks)


CSS = """
@page {size: A4; margin: 16.5mm 19mm 16mm;
  @bottom-left {content: "MISSION BIO-3B     /     RESEARCH NOTE     /     v1.0.0"; font: 8pt Arial; color: #506777;}
  @bottom-right {content: counter(page); font: 9pt Arial; color: #274c58;}}
body {margin:0; color:#192a36; font: 10.6pt/1.38 Georgia, 'Times New Roman', serif;}
h1 {margin:0 0 7mm; font: bold 26pt/1.1 Arial, sans-serif; color:#102d38; letter-spacing:-.4pt;}
h2 {margin:5mm 0 2mm; font: bold 13.5pt/1.2 Arial,sans-serif; color:#19565b; break-after:avoid;}
p {margin: 0 0 3mm; orphans:2; widows:2;} a {color:#18565b; text-decoration:underline;}
table {width:100%; border-collapse:collapse; font:9.2pt/1.35 Arial,sans-serif; margin:3mm 0 4mm; break-inside:avoid;}
th,td {padding:2mm 1.5mm; border-bottom:.25mm solid #d5dfe2; text-align:left;}
th {color:#1a4554; background:#e9f1f1; font-weight:600;}
img {display:block; width:96%; height:auto; margin:2mm auto;}
img+p {font-size:9.4pt; line-height:1.32; color:#36515e;}
pre {padding:2mm 3mm; background:#edf2f2; font:9pt monospace;}
.break {border:0; margin:0; height:0; break-after:page;}
"""


def main():
    source = (ROOT / "MANUSCRIPT_RNAAS_DRAFT.md").read_text(encoding="utf-8")
    browser = local_browser()
    if not browser:
        sys.exit("Set CHROME_PATH to a local Chromium, Chrome or Edge executable.")
    title = html.escape(source.splitlines()[0][2:])
    document = (
        '<!doctype html><meta charset="utf-8"><title>'
        + title
        + "</title><style>"
        + CSS
        + "</style>"
        + typeset(source)
    )
    with tempfile.TemporaryDirectory(prefix="jwst-note-") as tmp:
        tmp = Path(tmp)
        page = tmp / "note.html"
        page.write_text(document, encoding="utf-8")
        output = tmp / "note.pdf"
        args = [
            browser,
            "--headless",
            "--disable-gpu",
            "--disable-extensions",
            "--disable-background-networking",
            "--no-first-run",
            "--no-default-browser-check",
            "--host-resolver-rules=MAP * ~NOTFOUND",
            "--no-pdf-header-footer",
            "--user-data-dir=" + str(tmp / "profile"),
            "--print-to-pdf=" + str(output),
            page.as_uri(),
        ]
        subprocess.run(args, capture_output=True, check=True, timeout=60)
        # Chromium writes the wall clock in two fixed-width fields. Preserve PDF cross-reference offsets.
        pdf = re.sub(rb"D:\d{14}(?=[+\-Z])", b"D:20261210000000", output.read_bytes())
        dest = ROOT / "MANUSCRIPT_RNAAS_DRAFT.pdf"
        dest.write_bytes(pdf)
        print(dest)


if __name__ == "__main__":
    main()
