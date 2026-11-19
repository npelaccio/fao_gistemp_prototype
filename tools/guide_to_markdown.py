#!/usr/bin/env python3
"""
guide_to_markdown.py: write GUIDE.md (readable on GitHub) from GUIDE.html.

GitHub shows .html files as source code but renders Markdown. This converts the guide's content
(headings, paragraphs, lists, tables, notes, the column reference) to GitHub Markdown and replaces
the diagrams the HTML page draws in the browser with the PNG files written by
tools/make_guide_figures.py. Run both after changing GUIDE.html:

  python tools/make_guide_figures.py
  python tools/guide_to_markdown.py
"""
import re
from html.parser import HTMLParser
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
IMG = "docs/guide_images"
# diagram element id -> (image file, alt text); the three border-rule panels become one image
FIGURES = {
    "stripes": ("stripes.png", "Warming stripes, 1961-2025"),
    "patch": ("grid_patch.png", "Real 0.5-degree anomalies over northern France, September 2025"),
    "fig-poly": ("border_rule.png", "Country A and B on a grid: polygons, area fractions and full cells"),
    "fig-scan": ("scanline.png", "A scan row crossing a polygon outline four times"),
    "fig-region": ("region.png", "The region of one cell: 3 x 3 boxes of 5 degrees"),
    "records-map": ("map_records_2025.png", "Map of new country temperature records in 2025"),
}
SKIP_IDS = {"fig-frac", "fig-full"}
VOID = {"meta", "link", "br", "img", "hr", "input"}


class Node:
    def __init__(self, tag, attrs, parent=None):
        self.tag, self.attrs, self.parent, self.children = tag, dict(attrs), parent, []

    def cls(self):
        return self.attrs.get("class", "").split()


class Tree(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.root = Node("root", {})
        self.cur = self.root

    def handle_starttag(self, tag, attrs):
        n = Node(tag, attrs, self.cur)
        self.cur.children.append(n)
        if tag not in VOID:
            self.cur = n

    def handle_endtag(self, tag):
        n = self.cur
        while n is not self.root and n.tag != tag:
            n = n.parent
        if n is not self.root:
            self.cur = n.parent

    def handle_data(self, data):
        self.cur.children.append(data)


def find(node, pred):
    if isinstance(node, Node):
        if pred(node):
            return node
        for c in node.children:
            r = find(c, pred)
            if r is not None:
                return r
    return None


def slug(text):
    s = re.sub(r"[^\w\- ]", "", text.lower()).strip()
    return re.sub(r" ", "-", s)


class Md:
    def __init__(self):
        self.anchors = {}

    # ---------------- inline
    def inline(self, node):
        out = []
        for c in node.children:
            if isinstance(c, str):
                out.append(re.sub(r"\s+", " ", c).replace("<", "&lt;"))   # plain text, not HTML
                continue
            t = c.tag
            if t in ("b", "strong"):
                inner = self.inline(c).strip()
                out.append(f"**{inner}**" if inner else "")
            elif t in ("i", "em"):
                inner = self.inline(c).strip()
                out.append(f"*{inner}*" if inner else "")
            elif t == "code":
                out.append("`" + self.text(c).strip() + "`")
            elif t == "a":
                href = c.attrs.get("href", "")
                if href.startswith("#"):
                    href = "#" + self.anchors.get(href[1:], href[1:])
                out.append(f"[{self.inline(c).strip()}]({href})")
            elif t == "sup":
                out.append("^" + self.text(c))
            elif t == "br":
                out.append("<br>")
            elif t == "span" and "pill" in c.cls():
                out.append("`" + self.text(c).strip() + "`")
            else:
                out.append(self.inline(c))
        return "".join(out)

    def text(self, node):
        return "".join(c if isinstance(c, str) else self.text(c) for c in node.children)

    # ---------------- blocks
    def blocks(self, node, depth=0):
        out = []
        for c in node.children:
            if isinstance(c, str):
                if c.strip():
                    out.append(re.sub(r"\s+", " ", c).strip())
                continue
            out += self.block(c, depth)
        return out

    def block(self, n, depth):
        t, cls, nid = n.tag, n.cls(), n.attrs.get("id")
        if t in ("script", "style", "nav", "title", "meta", "link"):
            return []
        if nid in SKIP_IDS:
            return []
        if nid in FIGURES or (t == "img" and "base64" in n.attrs.get("src", "")):
            f, alt = FIGURES[nid if nid in FIGURES else "records-map"]
            return [f"![{alt}]({IMG}/{f})"]
        if re.fullmatch(r"h[1-4]", t):
            level = int(t[1])
            return ["#" * level + " " + self.inline(n).strip()]
        if t == "p":
            txt = self.inline(n).strip()
            if not txt:
                return []
            if "eyebrow" in cls:
                return [f"*{txt}*"]
            if "mono" in cls:
                raw = self.text(n).strip()
                return ["```\n" + raw + "\n```"] if "\n" in raw else ["`" + raw + "`"]
            return [txt]
        if t == "figcaption":
            return [f"*{self.inline(n).strip()}*"]
        if t in ("ul", "ol"):
            return [self.listing(n, t == "ol", 0)]
        if t == "table":
            return [self.table(n)]
        if t == "div" and ("note" in cls or "callout" in cls):
            inner = self.blocks(n, depth + 1)
            lines = []
            for b in inner:
                b = re.sub(r"^#+ (.*)$", r"**\1**", b)
                lines += [("> " + l) if l else ">" for l in b.split("\n")] + [">"]
            return ["\n".join(lines[:-1])]
        if t == "div" and "facts" in cls:
            items = []
            for f in n.children:
                if isinstance(f, Node):
                    b = find(f, lambda x: x.tag == "b")
                    s = find(f, lambda x: x.tag == "span")
                    items.append(f"- **{self.text(b).strip()}** {self.text(s).strip()}")
            return ["\n".join(items)]
        if t == "div" and "stripes-axis" in cls:
            return []
        if t == "div" and "panel" in cls:     # figure panel: its title is part of the image
            return [b for b in self.blocks(n, depth) if not b.startswith("#")]
        return self.blocks(n, depth)

    def listing(self, n, ordered, level):
        lines, k = [], 0
        for li in n.children:
            if not isinstance(li, Node) or li.tag != "li":
                continue
            k += 1
            marker = f"{k}." if ordered else "-"
            text_parts, sub = [], []
            for c in li.children:
                if isinstance(c, Node) and c.tag in ("ul", "ol"):
                    sub.append(self.listing(c, c.tag == "ol", level + 1))
                elif isinstance(c, Node) and c.tag == "div":
                    text_parts.append(self.inline(c))
                else:
                    tmp = Node("span", {})
                    tmp.children = [c]
                    text_parts.append(self.inline(tmp))
            pad = "   " * level
            lines.append(f"{pad}{marker} " + re.sub(r"\s+", " ", "".join(text_parts)).strip())
            lines += sub
        return "\n".join(lines)

    def table(self, n):
        rows = []
        for tr in self._all(n, "tr"):
            cells = [c for c in tr.children if isinstance(c, Node) and c.tag in ("td", "th")]
            rows.append([self.inline(c).strip().replace("|", "\\|") for c in cells])
        if not rows:
            return ""
        has_head = find(n, lambda x: x.tag == "thead") is not None
        if not has_head:                       # column reference tables: name | meaning
            rows = [["Column", "Meaning"]] + rows
        width = max(len(r) for r in rows)
        rows = [r + [""] * (width - len(r)) for r in rows]
        out = ["| " + " | ".join(rows[0]) + " |", "|" + "---|" * width]
        out += ["| " + " | ".join(r) + " |" for r in rows[1:]]
        return "\n".join(out)

    def _all(self, n, tag):
        res = []
        for c in n.children:
            if isinstance(c, Node):
                if c.tag == tag:
                    res.append(c)
                res += self._all(c, tag)
        return res


def main():
    html = (ROOT / "GUIDE.html").read_text(encoding="utf-8")
    tree = Tree()
    tree.feed(html)
    main_node = find(tree.root, lambda x: x.tag == "main")
    md = Md()
    # anchors: map the HTML ids used in links to GitHub's heading anchors
    def collect(node):
        if isinstance(node, Node):
            if re.fullmatch(r"h[1-4]", node.tag) and node.attrs.get("id"):
                md.anchors[node.attrs["id"]] = slug(md.text(node))
            for c in node.children:
                collect(c)
    collect(main_node)
    body = md.blocks(main_node)
    toc = ["## Contents", ""]
    for hid, s in md.anchors.items():
        node = find(main_node, lambda x, hid=hid: x.attrs.get("id") == hid)
        if node.tag == "h2":
            toc.append(f"- [{md.text(node).strip()}](#{s})")
    header = ["<!-- Generated from GUIDE.html by tools/guide_to_markdown.py; edit GUIDE.html, then rerun. -->", ""]
    text = "\n\n".join(b for b in body if b.strip())
    # put the contents list right after the lede paragraph (before the stripes figure)
    first_img = text.find("![Warming stripes")
    text = text[:first_img] + "\n".join(toc) + "\n\n" + text[first_img:]
    text = re.sub(r"\n{3,}", "\n\n", text)
    (ROOT / "GUIDE.md").write_text("\n".join(header) + text.strip() + "\n", encoding="utf-8")
    print("wrote GUIDE.md:", len(text.splitlines()), "lines")


if __name__ == "__main__":
    main()
