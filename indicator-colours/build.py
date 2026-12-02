#!/usr/bin/env python3
"""Inline font, CSS, Three.js and app code into one standalone HTML file."""
import base64, pathlib, re

ROOT = pathlib.Path(__file__).resolve().parent
SKILL = pathlib.Path.home() / ".claude/skills/marble-builder"

font = base64.b64encode((SKILL / "assets/fonts/Baloo2-variable.ttf").read_bytes()).decode()
css = (SKILL / "assets/marble-ui.css").read_text()
css = css.replace('url("./fonts/Baloo2-variable.ttf")', 'url(data:font/ttf;base64,__FONT__)')
three = (ROOT / "vendor/three.min.js").read_text()
three = re.sub(r"^console\.warn\([^\n]*?\),", "void 0,", three, count=1)
vocab = (SKILL / "examples/vocabulary.js").read_text()
# place word help next to the word itself, not under the whole paragraph
vocab = vocab.replace("(anchor.closest('#instruction')||anchor).getBoundingClientRect()", "anchor.getBoundingClientRect()")
assert "anchor.getBoundingClientRect()" in vocab
opening = (SKILL / "examples/opening.mjs").read_text().replace("export function createOpening", "function createOpening")
app = (ROOT / "src/app.js").read_text()
ofl = (SKILL / "assets/fonts/OFL.txt").read_text()
three_license = (ROOT / "vendor/three-LICENSE").read_text()

for name, src in [("three", three), ("vocab", vocab), ("opening", opening), ("app", app)]:
    assert "</script" not in src.lower(), name

html = (ROOT / "src/shell.html").read_text()
parts = {
    "/*__CSS__*/": css,
    "/*__THREE__*/": three,
    "/*__VOCAB__*/": vocab,
    "/*__OPENING__*/": opening,
    "/*__APP__*/": app,
    "__OFL__": ofl.replace("--", "- -"),
    "__THREE_LICENSE__": three_license.replace("--", "- -"),
}
for key, value in parts.items():
    assert key in html, key
    html = html.replace(key, value)
html = html.replace("__FONT__", font)
# artwork (PNG on a flat green background; the app keys the green out as it loads)
import json
assets = {f.stem: "data:image/png;base64," + base64.b64encode(f.read_bytes()).decode() for f in sorted((ROOT / "assets").glob("*.png"))}
assert "__ASSETS_MAP__" in html
html = html.replace("__ASSETS_MAP__", json.dumps(assets))
out = ROOT / "indicator-colours.html"
out.write_text(html)
print(out, round(out.stat().st_size / 1e6, 2), "MB")
