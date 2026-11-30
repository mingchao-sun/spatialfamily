"""Converts dev/docs_html/<lang>/<analysis>.html to docs/<lang>/<analysis>.md (and writes docs/README.md).
Run from the module folder after dev/make_docs.R:  python dev/html_to_md.py
"""
import os, re, html
from html.parser import HTMLParser

os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

SUP = str.maketrans("0123456789+-=()n", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁼⁽⁾ⁿ")
SUB = str.maketrans("0123456789+-=()", "₀₁₂₃₄₅₆₇₈₉₊₋₌₍₎")


class Conv(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.out = []; self.stack = []; self.table = None; self.row = None; self.cell = None; self.cells_buf = None

    def w(self, s):
        if self.cell is not None: self.cell.append(s)
        else: self.out.append(s)

    def handle_starttag(self, tag, attrs):
        if tag in ("h3", "h4"): self.out.append("\n\n" + ("# " if tag == "h3" else "## "))
        elif tag == "p": self.out.append("\n\n")
        elif tag == "ul": self.out.append("\n")
        elif tag == "li": self.out.append("\n- ")
        elif tag in ("b", "strong"): self.w("**")
        elif tag in ("i", "em"): self.w("*")
        elif tag == "code": self.w("`")
        elif tag in ("sup", "sub"): self.stack.append((tag, len(self.out) if self.cell is None else len(self.cell)))
        elif tag == "table": self.table = []
        elif tag == "tr": self.row = []
        elif tag in ("td", "th"): self.cell = []

    def handle_endtag(self, tag):
        if tag in ("h3", "h4"): self.out.append("\n")
        elif tag in ("b", "strong"): self.w("**")
        elif tag in ("i", "em"): self.w("*")
        elif tag == "code": self.w("`")
        elif tag in ("sup", "sub"):
            t, pos = self.stack.pop()
            buf = self.out if self.cell is None else self.cell
            txt = "".join(buf[pos:]); del buf[pos:]
            tbl = (SUP if t == "sup" else SUB)
            conv = txt.translate(tbl)
            ok = all(ch in "0123456789+-=()n" for ch in txt) if t == "sup" else all(ch in "0123456789+-=()" for ch in txt)
            buf.append(conv if ok else ("^" if t == "sup" else "_") + "{" + txt + "}")
        elif tag in ("td", "th"):
            self.row.append("".join(self.cell).strip().replace("|", "\\|")); self.cell = None
        elif tag == "tr":
            self.table.append(self.row); self.row = None
        elif tag == "table":
            rows = self.table; self.table = None
            if rows:
                w = max(len(r) for r in rows)
                lines = ["| " + " | ".join(rows[0] + [""] * (w - len(rows[0]))) + " |", "|" + "---|" * w]
                for r in rows[1:]: lines.append("| " + " | ".join(r + [""] * (w - len(r))) + " |")
                self.out.append("\n\n" + "\n".join(lines) + "\n")

    def handle_data(self, data):
        self.w(data)


def convert(src):
    c = Conv(); c.feed(src)
    text = "".join(c.out)
    text = re.sub(r"\n{3,}", "\n\n", text).strip() + "\n"
    return text


TITLES = {
    "en": {"swm": "Spatial Weights", "moran": "Global Spatial Autocorrelation", "lisa": "Local Spatial Autocorrelation", "sreg": "Spatial Regression", "span": "Spatial Panel Regression",
           "gwr": "Geographically Weighted Regression", "agg": "Industrial Agglomeration", "gravity": "Gravity Model (PPML)", "spdid": "Spatial DID (Spillovers)"},
    "ja": {"swm": "空間ウェイト", "moran": "大域的空間自己相関", "lisa": "局所的空間自己相関", "sreg": "空間回帰", "span": "空間パネル回帰", "gwr": "地理的加重回帰",
           "agg": "産業集積", "gravity": "重力モデル（PPML）", "spdid": "空間DID（波及）"},
    "zh": {"swm": "空间权重", "moran": "全局空间自相关", "lisa": "局部空间自相关", "sreg": "空间回归", "span": "空间面板回归", "gwr": "地理加权回归",
           "agg": "产业集聚", "gravity": "引力模型（PPML）", "spdid": "空间 DID（溢出）"},
}
INDEX = {
    "en": ("Documentation", "Data and setup guides and method notes of the analyses (jamovi menu: Spatial). Each page starts with the sample data and the expected results, then explains the options and the method.",
           "Other languages"),
    "ja": ("ドキュメント", "各分析のデータと設定のガイド、および手法の説明（jamovi メニュー：Spatial）。各ページは、サンプルデータと期待される結果から始まり、オプションと手法を説明します。", "他の言語"),
    "zh": ("文档", "各分析的数据与设置指南和方法说明（jamovi 菜单：Spatial）。每页先给出示例数据与预期结果，再说明选项与方法。", "其他语言"),
}

for lang in ("en", "ja", "zh"):
    os.makedirs("docs/" + lang, exist_ok=True)
    for key in TITLES[lang]:
        src = open("dev/docs_html/%s/%s.html" % (lang, key), encoding="utf-8").read()
        md = convert(src)
        open("docs/%s/%s.md" % (lang, key), "w", encoding="utf-8", newline="\n").write(md)
    h, intro, other = INDEX[lang]
    lines = ["# spatialfamily: " + h, "", intro, ""]
    for key, t in TITLES[lang].items(): lines.append("- [%s](%s.md)" % (t, key))
    lines += ["", "%s: %s" % (other, " | ".join("[%s](../%s/README.md)" % (n, l) for l, n in (("en", "English"), ("ja", "日本語"), ("zh", "中文")) if l != lang)), ""]
    open("docs/%s/README.md" % lang, "w", encoding="utf-8", newline="\n").write("\n".join(lines))
print("docs written")
