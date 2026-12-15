#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v126: on top of the wide v125 panel, append "(KO)" to both y-axis titles
(HGT-related <module> (KO) module abundance). The text operators inside the
embedded form are edited in place so the Helvetica font, the minus glyph and
the kerning stay untouched; the line is re-centred by shifting its baseline."""
import os, re, sys, fitz

ROOT = os.environ.get("FMT_PROJECT_ROOT") or os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BASE = os.path.join(os.environ.get("FMT_OUT_DIR", os.path.join(ROOT, "outputs")), "panels")
SRC = os.path.join(BASE, "Fig6d_PFAM_modules_baselineP_wide_v125.pdf")
OUT = os.path.join(BASE, "Fig6d_PFAM_modules_baselineP_wide_v126.pdf")

LADD = fitz.get_text_length(" (KO)", fontname="helv", fontsize=15)
HALF = LADD / 2

def shift_tm(text, anchor, half):
    # shift the y component of the Tm that immediately precedes the title operator
    pat = re.compile(r"(0\.00 15\.00 -15\.00 0\.00 ([\d.]+) ([\d.]+) Tm)\s*(\[?\(HGT-related " + re.escape(anchor) + r")")
    m = pat.search(text)
    if not m:
        return text, None
    y = float(m.group(3)) - half
    new = "0.00 15.00 -15.00 0.00 %s %.2f Tm" % (m.group(2), y)
    return text[:m.start(1)] + new + text[m.end(1):], y

doc = fitz.open(SRC)
target = None
for x in range(1, doc.xref_length()):
    try:
        s = doc.xref_stream(x)
    except Exception:
        continue
    if s and b"(HGT-related T)" in s and b"(HGT-related Colonization / adhesion)" in s:
        target = x; break
if target is None:
    sys.exit("could not locate the axis-title text operators")

t = doc.xref_stream(target).decode("latin-1")
old_l = "[(HGT-related T) 120 (r) 10 (anslation)] TJ"
old_r = "(HGT-related Colonization / adhesion) Tj"
assert old_l in t and old_r in t, "unexpected text operators"
t = t.replace(old_l, "[(HGT-related T) 120 (r) 10 (anslation) ( (KO))] TJ")
t = t.replace(old_r, "(HGT-related Colonization / adhesion \\(KO\\)) Tj")
t, y1 = shift_tm(t, "T)", HALF)
t, y2 = shift_tm(t, "Colonization", HALF)
doc.update_stream(target, t.encode("latin-1"))
doc.save(OUT, deflate=True, garbage=4)
doc.close()
print("wrote", os.path.basename(OUT), "| title baselines shifted to", y1, y2)
