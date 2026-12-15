"""把 PDF 中字距被拉伸/挤压的文本串按 Arial 真实度量重排。

svglite 写出的 SVG 带 textLength + lengthAdjust='spacingAndGlyphs'，
rsvg-convert 会按目标总宽重新分配字距，个别字符串（如含 "11" 的）
被分偏，导致同图内字距不均。这里逐字符比对 Arial 度量，
偏差超过阈值就把整串重排为等宽推进。
"""
import fitz, sys, os

ARIAL = "/System/Library/Fonts/Supplemental/Arial.ttf"
ARIAL_BOLD = "/System/Library/Fonts/Supplemental/Arial Bold.ttf"
f_reg = fitz.Font(fontfile=ARIAL)
f_bold = fitz.Font(fontfile=ARIAL_BOLD)
TOL = 0.02          # 允许 2% 偏差


def expected_adv(font, ch):
    try:
        return font.glyph_advance(ord(ch))   # 已是 em 单位
    except Exception:
        return None


def scan(page):
    bad = []
    for b in page.get_text("rawdict")["blocks"]:
        if b["type"] != 0:
            continue
        for l in b["lines"]:
            nx, ny = l.get("dir", (1, 0))
            # 水平与竖排都要检查（y 轴标题是竖排）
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
            print(f"    {path.split('/')[-1]:34s} 修: {t['text']!r} 偏差 {t['dev']*100:.1f}%")
        total += len(bad)
    if total:
        doc.saveIncr()          # 原文件增量保存，保持文件名不变
    doc.close()
    return total


if __name__ == "__main__":
    n = 0
    for p in sys.argv[1:]:
        n += fix(p)
    print(f"共修正 {n} 处")
