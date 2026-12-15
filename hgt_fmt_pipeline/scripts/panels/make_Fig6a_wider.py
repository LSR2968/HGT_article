#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Widen panel A: shift the right half right to increase the column gap, and move the
separator halfway. The left column (cohort and timeline), canvas size and y coordinates
are unchanged.
"""
import os, fitz

ROOT = os.environ.get("FMT_PROJECT_ROOT") or os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BASE = os.path.join(os.environ.get("FMT_OUT_DIR", os.path.join(ROOT, "outputs")), "panels")
os.makedirs(BASE, exist_ok=True)
SRC = os.path.join(BASE, "Fig6a_cohort_overview_v39.pdf")
OUT = os.path.join(BASE, "Fig6a_cohort_overview_v40.pdf")

DIV = 266.04      # original separator position
A_END = 264.0     # after the left-column content (>12 tick at 262.2)
C_START = 268.0   # before the right-column content (first element at 270.2)
SHIFT_DIV = 20.0  # shift the separator right
SHIFT_RIGHT = 40.0  # shift the right column right

src = fitz.open(SRC); p = src[0]
W, H = p.rect.width, p.rect.height
doc = fitz.open(); page = doc.new_page(width=W, height=H)
page.show_pdf_page(fitz.Rect(0, 0, A_END, H), src, 0, clip=fitz.Rect(0, 0, A_END, H))
page.show_pdf_page(fitz.Rect(A_END + SHIFT_DIV, 0, C_START + SHIFT_DIV, H), src, 0,
                   clip=fitz.Rect(A_END, 0, C_START, H))
page.show_pdf_page(fitz.Rect(C_START + SHIFT_RIGHT, 0, W + SHIFT_RIGHT, H), src, 0,
                   clip=fitz.Rect(C_START, 0, W, H))
doc.save(OUT, deflate=True, garbage=4); doc.close()
src.close()

chk = fitz.open(OUT)
chk[0].get_pixmap(dpi=600).save(OUT.replace(".pdf", ".png"))
print(f"Output {os.path.basename(OUT)}  {chk[0].rect.width:.0f}x{chk[0].rect.height:.0f}pt")
chk.close()
