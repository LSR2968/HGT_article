#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Assemble panel PDFs into an A4 main figure (Figure 4).

Usage:
    python3 tools/Fig4_assemble_main.py \
        --base assembly_base_A4.pdf --out Fig4_assembly_A4.pdf \
        --panel A:Fig4_A_cohorts.pdf:28.35,28.35,296.92,269.72 ...

Panel slots use the final A4 layout (units: pt; 1 mm = 2.8346 pt);
--base is a page frame containing panel letters and layout guides; panel areas are cleared before replacement.
"""
import argparse, os
import pymupdf as fitz

LETTER_POS = {"A": (29.197, 22.677), "B": (293.513, 22.677), "C": (29.197, 275.385),
              "D": (177.165, 275.385), "E": (403.635, 275.385),
              "F": (29.197, 566.500), "G": (297.766, 566.500)}


def parse_panel(arg):
    name, path, rect = arg.split(":")
    x0, y0, x1, y1 = (float(v) for v in rect.split(","))
    return name, path, fitz.Rect(x0, y0, x1, y1)


def letters_on_page(page):
    """Return {letter: bbox} to identify letters covered by new panels."""
    out = {}
    for blk in page.get_text("dict")["blocks"]:
        for line in blk.get("lines", []):
            for sp in line.get("spans", []):
                t = sp["text"].strip()
                if len(t) == 1 and t in LETTER_POS:
                    out[t] = fitz.Rect(sp["bbox"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True, help="Base PDF containing panel letters and layout.")
    ap.add_argument("--out", required=True, help="Output PDF.")
    ap.add_argument("--panel", action="append", required=True,
                    help="letter:panel.pdf:x0,y0,x1,y1 (slot in pt).")
    ap.add_argument("--font", default="/System/Library/Fonts/Supplemental/Arial Bold.ttf",
                    help="Font file used to redraw panel letters.")
    args = ap.parse_args()

    doc = fitz.open(args.base)
    page = doc[0]

    font_name, font_buf = "hebo", None
    for f in page.get_fonts(full=True):
        if "Bold" in f[3]:
            _, _, _, buf = doc.extract_font(f[0])
            if buf:
                font_name, font_buf = "LetterFont", buf
                break

    before = letters_on_page(page)
    panels = [parse_panel(p) for p in args.panel]

    # 1) Clear old panel areas.
    for _, _, rect in panels:
        page.add_redact_annot(fitz.Rect(rect.x0 + 0.6, rect.y0 + 0.6,
                                        rect.x1 - 0.6, rect.y1 - 0.6), fill=(1, 1, 1))
    page.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE,
                          graphics=fitz.PDF_REDACT_LINE_ART_REMOVE_IF_TOUCHED,
                          text=fitz.PDF_REDACT_TEXT_REMOVE)

    # 2) Place new panels.
    lost = sorted(set(before) - set(letters_on_page(page)))
    # Redraw any letter intersecting a panel rectangle, even partially, to avoid covering its top half.
    for name, bbox in before.items():
        if name in lost:
            continue
        for _, _, rect in panels:
            if bbox.intersects(rect):
                lost.append(name)
                break
    lost = sorted(lost)
    for _, path, rect in panels:
        src = fitz.open(path)
        page.show_pdf_page(rect, src, 0, keep_proportion=False)
        src.close()

    # 3) Restore cleared letters (use the base font when available, otherwise a system font).
    if lost:
        # Remove the old letter (possibly only half remains), then redraw it at the same position.
        for t in lost:
            if t in before:
                page.add_redact_annot(before[t], fill=(1, 1, 1))
        if lost and any(t in before for t in lost):
            page.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE,
                                  graphics=fitz.PDF_REDACT_LINE_ART_NONE,
                                  text=fitz.PDF_REDACT_TEXT_REMOVE)
        if font_buf:
            page.insert_font(fontname=font_name, fontbuffer=font_buf)
        else:
            page.insert_font(fontname=font_name, fontfile=args.font)
        for t in lost:
            page.insert_text(LETTER_POS[t], t, fontname=font_name, fontsize=9, color=(0, 0, 0))

    doc.save(args.out, garbage=3, deflate=True)
    doc.close()
    print(f"Written {args.out}; restored letters: {lost or 'none'}")


if __name__ == "__main__":
    main()
