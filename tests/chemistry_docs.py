"""Offline checks for chapter 5 links, commands and Word editions.
第五章离线检查。只读仓库自带的教材和图片，排除环境、缓存和个人数据。
"""
import ast
import hashlib
from pathlib import Path
import re
from urllib.parse import unquote, urlsplit
import xml.etree.ElementTree as ET
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
CH = ROOT / "05-computational-chemistry"
DOCS = CH / "docs"
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
R = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
RAW = "https://raw.githubusercontent.com/fengzian0116/OpenOmicsLab/main/"
REPO = "https://github.com/fengzian0116/OpenOmicsLab/"
BLOCK = re.compile(r"^```(python|powershell|bash|sh|text)\n(.*?)^```$", re.M | re.S)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def local_link(page, url):
    # Also check the repository paths behind direct downloads and embedded GitHub links.
    # 同时检查直接下载链接和 Word 中指向本仓库的路径。
    here = page.parent
    for prefix in (RAW, REPO + "blob/main/", REPO + "tree/main/"):
        if url.startswith(prefix):
            here, url = ROOT, url[len(prefix):]
            break
    parsed = urlsplit(url)
    if parsed.scheme or parsed.netloc:
        return
    dest = (here / unquote(parsed.path)).resolve() if parsed.path else page
    check(dest.is_relative_to(ROOT) and dest.exists(), f"{page.name}: missing {url}")
    if parsed.fragment and dest.suffix == ".md":
        text = dest.read_text(encoding="utf-8")
        anchor = unquote(parsed.fragment)
        tags = re.findall(r'<a (?:name|id)="([^"]+)"', text)
        headings = re.findall(r"^#+ (.+)$", text, re.M)
        tags.extend(re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-") for h in headings)
        check(anchor in tags, f"{page.name}: unknown anchor {url}")


def lesson(page):
    text = page.read_text(encoding="utf-8")
    check(text.count("```") % 2 == 0, f"{page.name}: unmatched fence")
    for url in re.findall(r"\]\(([^)]+)\)", text):
        local_link(page, url)
    for lang, code in BLOCK.findall(text):
        if lang == "python":
            ast.parse(code, filename=str(page))
    if page.name.endswith(".en.md"):
        zh = page.with_name(page.name.replace(".en.md", ".md"))
        check(BLOCK.findall(text) == BLOCK.findall(zh.read_text(encoding="utf-8")),
              f"{page.name}: commands differ between languages")


def edition(lang):
    page = DOCS / f"05-computational-chemistry.{lang}.docx"
    expected = list(DOCS.glob("*.png")) + [DOCS / "figures/cover.png"]
    for loc in (("en", "zh-CN") if lang == "bilingual" else (lang,)):
        expected.extend((DOCS / "figures").glob(f"*.{loc}.png"))
    with ZipFile(page) as z:
        check(z.testzip() is None, f"{page.name}: corrupt archive")
        doc = ET.fromstring(z.read("word/document.xml"))
        rels = {e.get("Id"): e.get("Target") for e in
                ET.fromstring(z.read("word/_rels/document.xml.rels"))}
        marks = [e.get(W + "name") for e in doc.iter(W + "bookmarkStart")]
        check(marks and len(set(marks)) == len(marks), f"{page.name}: bookmark list")
        for link in doc.iter(W + "hyperlink"):
            if link.get(W + "anchor"):
                check(link.get(W + "anchor") in marks, f"{page.name}: broken bookmark")
            if link.get(R + "id"):
                local_link(page, rels[link.get(R + "id")])
        used = {rels[e.attrib[R + "embed"]] for e in doc.iter() if R + "embed" in e.attrib}
        check({hashlib.sha256(z.read("word/" + f)).digest() for f in used} ==
              {hashlib.sha256(f.read_bytes()).digest() for f in expected},
              f"{page.name}: embedded figures differ from the published PNGs")
        print(f"{page.name}: {len(marks)} bookmarks, {len(used)} embedded images")


if __name__ == "__main__":
    pages = sorted(CH.glob("*.md")) + sorted(DOCS.glob("*.md"))
    for page in pages:
        lesson(page)
    for lang in ("zh-CN", "en", "bilingual"):
        edition(lang)
    print(f"PASS: {len(pages)} Markdown files and all three Word editions.")
