"""Reorder PDF text strings whose spacing was stretched or compressed, using Arial metrics.

svglite writes SVG text with textLength + lengthAdjust='spacingAndGlyphs',
rsvg-convert redistributes spacing to the target width; some strings (for example those containing "11")
become uneven. This tool compares glyph-by-glyph Arial metrics and
repositions the whole string with uniform advances when the deviation exceeds a threshold.
"""
import fitz, sys, os

ARIAL = "/System/Library/Fonts/Supplemental/Arial.ttf"
ARIAL_BOLD = "/System/Library/Fonts/Supplemental/Arial Bold.ttf"
f_reg = fitz.Font(fontfile=ARIAL)
f_bold = fitz.Font(fontfile=ARIAL_BOLD)
TOL = 0.02          # Allow 2% deviation


def expected_adv(font, ch):
    try:
        return font.glyph_advance(ord(ch))   # Already in em units.
    except Exception:
        return None


def scan(page):
    bad = []
    for b in page.get_text("rawdict")["blocks"]:
        if b["type"] != 0:
            continue
        for l in b["lines"]:
            nx, ny = l.get("dir", (1, 0))
            # Check both horizontal and vertical text (y-axis titles are vertical).
            for s in l["spans"]:
                ch = s["chars"]
                if len(ch) < 2:
                    continue
                font = f_bold if "Bold" in s["font"] else f_reg
                worst = 0.0
                for i in range(len(ch) - 1):
                    a = ch[i]["c"]
                    if a.isspace():
                        continue
                    exp = expected_adv(font, a)
                    if not exp or exp < 0.05:
                        continue
                    adv = ((ch[i+1]["origin"][0]-ch[i]["origin"][0])*nx +
                           (ch[i+1]["origin"][1]-ch[i]["origin"][1])*ny) / s["size"]
                    worst = max(worst, abs(adv-exp)/exp)
                if worst > TOL:
                    bad.append({
                        "text": "".join(c["c"] for c in ch),
                        "rect": fitz.Rect(s["bbox"]),
                        "origin": (ch[0]["origin"][0], ch[0]["origin"][1]),
                        "size": s["size"],
                        "color": s["color"],
                        "bold": "Bold" in s["font"],
                        "dev": worst,
                        "dir": (nx, ny),
                    })
    return bad


def fix(path):
    doc = fitz.open(path)
    total = 0
    for page in doc:
        bad = scan(page)
        if not bad:
            continue
        for t in bad:
            r = fitz.Rect(t["rect"].x0, t["rect"].y0 - 1,
                          t["rect"].x1 + 0.3, t["rect"].y1 + 1)
            page.add_redact_annot(r, fill=False)
        page.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE,
                              graphics=fitz.PDF_REDACT_LINE_ART_NONE,
                              text=fitz.PDF_REDACT_TEXT_REMOVE)
        for t in bad:
            c = t["color"]
            rgb = tuple(((c >> s) & 0xFF) / 255 for s in (16, 8, 0))
            nx, ny = t["dir"]
            rot = 90 if (abs(nx) < 0.5 and ny < 0) else (270 if (abs(nx) < 0.5 and ny > 0) else 0)
            page.insert_text(t["origin"], t["text"], fontsize=t["size"],
                             fontname="ArialFix",
                             fontfile=ARIAL_BOLD if t["bold"] else ARIAL,
                             color=rgb, rotate=rot)
            print(f"    {path.split('/')[-1]:34s} fix: {t['text']!r} deviation {t['dev']*100:.1f}%")
        total += len(bad)
    if total:
        doc.saveIncr()          # Save incrementally, keeping the same file name.
    doc.close()
    return total


if __name__ == "__main__":
    n = 0
    for p in sys.argv[1:]:
        n += fix(p)
    print(f"Fixed {n} text strings")
