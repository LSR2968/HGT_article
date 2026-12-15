#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""在 v121 基础上把 D 子图画布加长：左子图原地不动，右子图整体右移 DELTA，
两子图之间的空白变大，其余内容（文字、配色、数据、P 值）逐字节保持 v121 原样。"""
import fitz, os

ROOT = os.environ.get("FMT_PROJECT_ROOT") or os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BASE = os.path.join(os.environ.get("FMT_OUT_DIR", os.path.join(ROOT, "outputs")), "panels")
os.makedirs(BASE, exist_ok=True)
SRC = os.path.join(BASE, "Fig6d_PFAM_modules_baselineP_wide_v121.pdf")
OUT = os.path.join(BASE, "Fig6d_PFAM_modules_baselineP_wide_v125.pdf")

SPLIT = 468.0   # 像素实测空白带 466.5–469.2pt：左面板竖排 P 值之后、右面板纵轴标题之前
DELTA = 57.5    # v125：按像素实测把间隙对齐 A/B 的 36.7pt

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
print(f"输出 {os.path.basename(OUT)}  {q.rect.width:.0f}x{q.rect.height:.0f}pt")
q.get_pixmap(dpi=600).save(OUT.replace(".pdf", ".png"))
chk.close()
src.close()
