#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Assemble rendered panel PDFs onto one A4 page with panel letters.

Usage:
    python3 python/assemble_a4.py --layout config/layout_fig4.json \
            --outdir results/06_figures [--out results/06_figures/Fig4_assembly_A4.pdf]

Layout JSON:
    {
      "page": {"width_mm": 210, "height_mm": 297},
      "letter": {"font_size": 9, "offset_mm": 3.5},
      "panels": [{"letter": "A", "file": "Fig4A_cohorts.pdf",
                  "slot_mm": [x0, y0, x1, y1]}, ...]
    }

Missing panel files are skipped with a warning (so that the script can be run
before all panels exist).
"""
import argparse
import json
import os
import re
import sys

import pymupdf as fitz

MM = 72.0 / 25.4


def load_layout(path):
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--layout", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    lay = load_layout(args.layout)
    pw = lay["page"]["width_mm"] * MM
    ph = lay["page"]["height_mm"] * MM
    letter_cfg = lay.get("letter", {})
    fs = float(letter_cfg.get("font_size", 9))
    off = float(letter_cfg.get("offset_mm", 3.5)) * MM

    out = args.out or os.path.join(args.outdir, "Fig4_assembly_A4.pdf")
    doc = fitz.open()
    page = doc.new_page(width=pw, height=ph)

    for p in lay["panels"]:
        letter = p.get("letter", "")
        f = os.path.join(args.outdir, p["file"])
        x0, y0, x1, y1 = [v * MM for v in p["slot_mm"]]
        if not os.path.exists(f):
            print(f"[WARN] panel {letter}: file not found, skipped: {f}")
            continue
        src = fitz.open(f)
        rect = fitz.Rect(x0, y0, x1, y1)
        page.show_pdf_page(rect, src, 0, keep_proportion=True)
        src.close()
        page.insert_text((x0, y0 - off), letter, fontname="hebo", fontsize=fs, color=(0, 0, 0))
        print(f"[ OK ] panel {letter}: {p['file']} -> slot "
              f"({x0 / MM:.1f}, {y0 / MM:.1f}, {x1 / MM:.1f}, {y1 / MM:.1f}) mm")

    doc.set_metadata({"title": lay.get("title", "Figure assembly")})
    doc.save(out, garbage=3, deflate=True)
    doc.close()
    print(f"written: {out} ({os.path.getsize(out) / 1e6:.2f} MB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
