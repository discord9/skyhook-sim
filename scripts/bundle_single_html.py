#!/usr/bin/env python3
"""把 web/ 折成一个自包含的 HTML：base64 wasm + 内联 CSS + 内联 JS。

产物 `web/skyhook_demo.html` 用 `file://` 直接打开即可运行，零网络请求
（wasm 走 base64 -> Uint8Array -> WebAssembly.instantiate）。

用法: python3 scripts/bundle_single_html.py [-o OUT] [--limit-kb 150]
"""
import base64
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WEB = ROOT / "web"
INDEX = WEB / "index.html"
CSS = WEB / "style.css"
JS = WEB / "app.js"
WASM = WEB / "skyhook_wasm.wasm"
OUT = WEB / "skyhook_demo.html"
LIMIT_KB = 150

CSS_TAG = '<link rel="stylesheet" href="style.css">'
JS_TAG = '<script type="module" src="app.js"></script>'
B64_OPEN = '<script id="wasm-b64" type="application/octet-stream">'
B64_CLOSE = "</script>"


def fail(msg: str) -> None:
    sys.exit("bundle: " + msg)


def main(argv) -> int:
    out = Path(argv[argv.index("-o") + 1]) if "-o" in argv else OUT
    limit = LIMIT_KB * 1024
    if "--limit-kb" in argv:
        limit = int(float(argv[argv.index("--limit-kb") + 1]) * 1024)

    for path in (INDEX, CSS, JS, WASM):
        if not path.is_file():
            fail(f"缺少 {path.relative_to(ROOT)}（先跑 scripts/build_web.py）")

    html = INDEX.read_text(encoding="utf-8")
    css = CSS.read_text(encoding="utf-8")
    js = JS.read_text(encoding="utf-8")
    wasm = WASM.read_bytes()

    for needle in (CSS_TAG, JS_TAG, B64_OPEN + B64_CLOSE):
        if needle not in html:
            fail(f"index.html 里找不到标记 {needle!r}")
    if "</script" in js.lower():
        fail("app.js 含 '</script'，无法原样内联")
    if "</style" in css.lower():
        fail("style.css 含 '</style'，无法原样内联")

    b64 = base64.b64encode(wasm).decode("ascii")
    wrapped = "\n".join(b64[i:i + 200] for i in range(0, len(b64), 200))
    html = html.replace(B64_OPEN + B64_CLOSE, B64_OPEN + "\n" + wrapped + "\n" + B64_CLOSE)
    html = html.replace(CSS_TAG, "<style>\n" + css + "</style>")
    html = html.replace(JS_TAG, '<script type="module">\n' + js + "</script>")
    html = html.replace("加载 skyhook_wasm.wasm …", "加载内联 wasm …")

    out.write_text(html, encoding="utf-8")
    size = out.stat().st_size
    print(f"wasm     : {WASM.relative_to(ROOT)} ({len(wasm)} bytes)")
    print(f"base64   : {len(b64)} chars ({len(b64) / len(wasm):.2f}x)")
    print(f"inlined  : css {len(css)} B + js {len(js)} B")
    print(f"output   : {out.relative_to(ROOT)} -> {size} bytes ({size / 1024:.1f} KiB) "
          f"[{'OK' if size < limit else 'TOO BIG'}: 上限 {limit} bytes]")
    for probe in (B64_OPEN, "atob(", "WebAssembly.instantiate(", '<script type="module">', "<style>"):
        print(f"  contains {probe!r}: {'yes' if probe in html else 'NO'}")
    if size >= limit:
        fail(f"{out.name} 超过 {limit} 字节预算（{size}）")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
