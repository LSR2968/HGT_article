#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Assemble Fig. 6 on an A4 landscape page: A=v40 / B=v49 / C=v51 / D=v124.
The D-panel gap is matched to the A/B gap.
"""
import os, fitz

ROOT = os.environ.get("FMT_PROJECT_ROOT") or os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BASE = os.path.join(os.environ.get("FMT_OUT_DIR", os.path.join(ROOT, "outputs")), "panels")
os.makedirs(BASE, exist_ok=True)
MM = 72 / 25.4
A4W, A4H = 297 * MM, 210 * MM
MX, MY, GAP, PAD = 10.0, 57.0, 12.0, 1.0

CLIP = {
    "Fig6a_cohort_overview_v40.pdf":              (24.0, 12.8, 24.0, 18.2),
    "Fig6b_first_post_pooled_v49.pdf":            (19.8, 18.8, 10.9, 26.3),
    "Fig6c_response_pooled_v51.pdf":              ( 9.1, 36.6,  1.5, 14.8),
    "Fig6d_PFAM_modules_baselineP_wide_v126.pdf":  (10.6, 10.1, 1.2, 13.8),
}

avail_w = A4W - 2 * MX
A_W = 495.0
B_W = avail_w - A_W - GAP
row1_h = 233.0   # keep the first-row height; centre A vertically when it is shorter

C_W = 198.5
row2_h = C_W / 0.82
D_W = avail_w - C_W - GAP

row2_y = MY + row1_h + GAP

PANELS = [
    ("A", "Fig6a_cohort_overview_v40.pdf",              MX,           MY,       A_W, row1_h),
    ("B", "Fig6b_first_post_pooled_v49.pdf",             MX + A_W + GAP, MY,     B_W, row1_h),
    ("C", "Fig6c_response_pooled_v51.pdf",              MX,           row2_y,   C_W, row2_h),
    ("D", "Fig6d_PFAM_modules_baselineP_wide_v126.pdf",  MX + C_W + GAP, row2_y + 16, D_W, row2_h - 16),
]

doc = fitz.open()
page = doc.new_page(width=A4W, height=A4H)
page.insert_text((MX, 26), "Figure 6", fontsize=13, fontname="hebo")

for tag, pdf, x, y, w, h in PANELS:
    src = fitz.open(os.path.join(BASE, pdf))
    sp = src[0]
    l, t, r, b = CLIP[pdf]
    clip = fitz.Rect(l - PAD, t - PAD, sp.rect.width - r + PAD, sp.rect.height - b + PAD)
    ar = clip.width / clip.height
    ww, hh = w, w / ar
    if hh > h:
        hh, ww = h, h * ar
    x0 = x + (w - ww) / 2
    y0 = y + ((h - hh) / 2 if tag == "A" else 0)
    page.show_pdf_page(fitz.Rect(x0, y0, x0 + ww, y0 + hh), src, 0, clip=clip)
    page.insert_text((x0, y0 - 2), tag, fontsize=11, fontname="hebo")
    print(f"{tag}: {ww:.0f}x{hh:.0f}pt @ ({x0:.0f},{y0:.0f})")

out = os.path.join(BASE, "Fig6_combined_A4_v92.pdf")
doc.save(out, deflate=True, garbage=4)
doc.close()
d = fitz.open(out)
pix = d[0].get_pixmap(dpi=300)
pix.save(os.path.join(BASE, "Fig6_combined_A4_v92.png"))
print(f"\nPDF {d[0].rect.width:.0f}x{d[0].rect.height:.0f}pt  bottom margin {A4H - (row2_y + row2_h):.0f}pt")
