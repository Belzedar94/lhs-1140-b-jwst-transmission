#!/usr/bin/env python3
"""Regenerate the two plots offline from the released tables, using bundled D3 and a local browser."""

import argparse
import base64
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
from reproduce_all_numbers import DATA, check_files, integer_mask, read_json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def plot_data():
    s = read_json(next(DATA.glob("*_summary.json")).name)
    manifest = read_json("mast_manifest.json")
    qc = read_json("visit_qc.json.gz")
    inputs = read_json("control_inputs.json.gz")
    keys = ("CH4.3.3", "CO2.4.3")
    bands = [s["bands"][k] for k in keys]
    paired = s["paired_b_reference"]
    rows = []
    if paired:
        title = "The same star, two planet transits"
        sub = "Compare the primary stack with e/b ratios after fitting residual stellar colors."
        rows.append(
            {
                "label": "19 primary",
                "values": [[b["amplitude_ppm"], b["error_ppm"]] for b in bands],
            }
        )
        p = [paired["bands"][k] for k in keys]
        rows.append(
            {
                "label": "15 paired e/b",
                "values": [[b["amplitude_ppm"], b["sigma_ppm"]] for b in p],
            }
        )
        note = "Both paired peaks lie within 0.3σ of zero. Bars show 1σ."
        subtitle = "Nineteen transits and a same-visit reference"
        programs = "GTO 1331  /  GO 6456, 9256  /  DD 12492"
        spec_note = "All 19 PRISM visits contribute at both carbon bands."
    else:
        visits = list(bands[0]["visit_z"])
        title = (
            "The four carbon-band visits"
            if len(visits) == 4
            else "The two G395H transits"
        )
        sub = "Each point measures a band in one visit. Horizontal bars show 1σ."
        for v in visits:
            rows.append(
                {
                    "label": qc[v]["mode"] + "  " + v.partition("-o")[2],
                    "values": [b["visit_amplitude_and_sigma_ppm"][v] for b in bands],
                }
            )
        if len(visits) == 4:
            note = "001 is GO 2334. Visits 024, 025 and 026 are GO 7073."
            subtitle = "Nine visits across four observing modes"
            programs = "GO 2334  /  DD 6543  /  GO 7073"
            spec_note = "The stack includes G235H, G395H, G395M and NIRISS/SOSS."
        else:
            note = "The two CO₂ contrasts have opposite signs. Band-consistency p = 0.0031."
            subtitle = "Four transits of a nearby rocky planet"
            programs = "GO 7073  /  CYCLE 4"
            spec_note = (
                "Two NIRISS/SOSS visits and two NIRSpec/G395H visits contribute."
            )
    either_blank = 0
    for k in keys:
        v = inputs["injections"][k]["0"]
        one = two = 0
        for encoded in v["visits_at_two"].values():
            bits = integer_mask(encoded)
            two |= one & bits
            one |= bits
        either_blank |= (
            two & integer_mask(v["flat_at_four"]) & integer_mask(v["stellar_at_four"])
        )
    return {
        "name": s["target"],
        "slug": manifest["slug"],
        "visits": s["visits"],
        "subtitle": subtitle,
        "programs": programs,
        "spectrum": s["consistency"]["spectrum"],
        "spectralNote": spec_note,
        "comparisonTitle": title,
        "comparisonSub": sub,
        "comparisonNote": note,
        "comparisons": rows,
        "models": s["models"],
        "mock": s["controls"]["oot_mock"]["empirical_p"],
        "parity": s["controls"]["odd_even"]["empirical_p"],
        "recovery": [[r for r in s["injections"] if r["template"] == k] for k in keys],
        "limits": [b["upper95_ppm"] for b in bands],
        "blankHits": either_blank.bit_count(),
    }


def local_browser():
    candidates = [
        os.environ.get("CHROME_PATH"),
        *(
            shutil.which(cmd)
            for cmd in (
                "chromium",
                "chromium-browser",
                "google-chrome",
                "chrome",
                "msedge",
            )
        ),
    ]
    for var in ("PROGRAMFILES", "PROGRAMFILES(X86)", "LOCALAPPDATA"):
        if os.environ.get(var):
            candidates.extend(
                str(Path(os.environ[var]) / p)
                for p in (
                    "Google/Chrome/Application/chrome.exe",
                    "Microsoft/Edge/Application/msedge.exe",
                )
            )
    candidates.extend(
        (
            "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
            "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
        )
    )
    return next(
        (str(Path(p).resolve()) for p in candidates if p and Path(p).is_file()), None
    )


def document(data):
    lib = (HERE / "vendor/d3.v7.min.js").read_text(encoding="utf-8")
    plot = (HERE / "figures.js").read_text(encoding="utf-8")
    payload = json.dumps(data, ensure_ascii=True, allow_nan=False)
    return (
        '<!doctype html><meta charset="utf-8"><title>JWST referee figures</title>'
        "<style>body{background:#101a25;color:#eff4f7;font:16px sans-serif}svg{display:block;max-width:100%;height:auto}"
        "a{color:#61dbc6;display:inline-block;margin:1em}</style><body><main></main>"
        "<script>"
        + lib
        + "</script><script>const data="
        + payload
        + ";\n"
        + plot
        + "</script></body>"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--html",
        type=Path,
        help="write a self-contained HTML page with PNG download links",
    )
    parser.add_argument(
        "--output-dir", type=Path, help="write both PNGs to this directory"
    )
    args = parser.parse_args()
    check_files()
    data = plot_data()
    html = document(data)
    if args.html:
        args.html.write_text(html, encoding="utf-8")
        return
    browser = local_browser()
    if not browser:
        sys.exit(
            "Use --html figures.html and open that file in a local browser, or set CHROME_PATH."
        )
    slug = data["slug"]
    full = (
        args.output_dir or ROOT / "referee_bundle"
    ) / "ADVERSARIAL_REFEREE_TESTS.png"
    thumb = (args.output_dir or ROOT / "skydex_finding") / (slug + "-thumb.png")
    with tempfile.TemporaryDirectory(prefix="jwst-figure-") as tmp:
        tmp = Path(tmp)
        page = tmp / "figure.html"
        page.write_text(html, encoding="utf-8")
        cmd = [
            browser,
            "--headless",
            "--disable-gpu",
            "--disable-extensions",
            "--disable-background-networking",
            "--no-first-run",
            "--no-default-browser-check",
            "--host-resolver-rules=MAP * ~NOTFOUND",
            "--user-data-dir=" + str(tmp / "profile"),
            "--virtual-time-budget=10000",
            "--dump-dom",
            page.as_uri(),
        ]
        result = subprocess.run(cmd, capture_output=True, timeout=60, check=True)
        for key, path in (("figure", full), ("thumb", thumb)):
            if key == "thumb" and not args.output_dir and not path.parent.is_dir():
                continue
            match = re.search(
                rb'id="download-'
                + key.encode()
                + rb'"[^>]+href="data:image/png;base64,([A-Za-z0-9+/=]+)"',
                result.stdout,
            )
            if not match:
                sys.exit(
                    "Browser could not export "
                    + key
                    + ". Use --html to inspect the local rendering."
                )
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(base64.b64decode(match[1], validate=True))
            print(path)


if __name__ == "__main__":
    main()
