#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Widen panel D from v121: keep the left subplot in place and shift the right subplot
right by DELTA. Text, colours, data and P values remain unchanged.
"""
import fitz, os

ROOT = os.environ.get("FMT_PROJECT_ROOT") or os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BASE = os.path.join(os.environ.get("FMT_OUT_DIR", os.path.join(ROOT, "outputs")), "panels")
os.makedirs(BASE, exist_ok=True)
SRC = os.path.join(BASE, "Fig6d_PFAM_modules_baselineP_wide_v121.pdf")
OUT = os.path.join(BASE, "Fig6d_PFAM_modules_baselineP_wide_v125.pdf")

SPLIT = 468.0   # measured blank band 466.5-469.2pt: after the left vertical P label, before the right y-axis title
DELTA = 57.5    # v125: align the gap to the A/B gap (36.7pt) by pixel measurement

src = fitz.open(SRC)
p = src[0]
W, H = p.rect.width, p.rect.height

doc = fitz.open()
page = doc.new_page(width=W + DELTA, height=H)
page.show_pdf_page(fitz.Rect(0, 0, SPLIT, H), src, 0, clip=fitz.Rect(0, 0, SPLIT, H))
page.show_pdf_page(fitz.Rect(SPLIT + DELTA, 0, W + DELTA, H), src, 0,
                   clip=fitz.Rect(SPLIT, 0, W, H))
doc.save(OUT, deflate=True, garbage=4)
doc.close()

chk = fitz.open(OUT)
q = chk[0]
print(f"Output {os.path.basename(OUT)}  {q.rect.width:.0f}x{q.rect.height:.0f}pt")
q.get_pixmap(dpi=600).save(OUT.replace(".pdf", ".png"))
chk.close()
src.close()
