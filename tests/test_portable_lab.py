"""Checks for the one-file simulation demonstration using only fictional aggregates."""

import base64
import hashlib
import re

import pytest

from oncopredict import portable_lab as lab

HTML = """<!doctype html><html><head><meta charset="utf-8">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'">
<link rel="stylesheet" href="lab.css">
<script defer src="lab-data.js"></script>
<script defer src="lab.js"></script></head>
<body><main id="main"><a href="index.html">Study home</a>
<a href="../reports/STEP15.md">Report</a><a href="../reports/STEP16.md">Audit</a>
<section id="decision"></section><section id="conditions"></section></main></body></html>
"""
CSS = "body { color: black; }\r\n"
DATA = 'window.ONCO_LAB = {"mean":0.003};\n'
JS = 'if (0 < window.ONCO_LAB.mean) document.title = "Δ µ";\r\n'


def test_portable_hashes_match_exact_inline_source_and_script_order():
    page = lab.package(HTML, CSS, DATA, JS).decode()
    assert " src=" not in page and "../" not in page and "index.html" not in page
    assert re.findall('href="(.*?)"', page) == ["#main", "#decision", "#conditions"]
    assert "\r" not in page
    assert "unsafe-inline" not in page and "'self'" not in page
    assert "connect-src 'none'" in page and "default-src 'none'" in page
    scripts = re.findall(r"<script>(.*?)</script>", page, re.DOTALL)
    assert scripts == [DATA, JS.replace("\r\n", "\n")]
    assert (
        page.index("</main>")
        < page.index("<script>")
        < page.rindex("</script>")
        < page.index("</body>")
    )
    style = re.search(r"<style>(.*?)</style>", page, re.DOTALL)[1]
    hashes = [
        base64.b64encode(hashlib.sha256(block.encode()).digest()).decode()
        for block in (*scripts, style)
    ]
    assert re.findall("'sha256-([^']+)'", page) == hashes
    assert page.index("Content-Security-Policy") < page.index("<style>")


@pytest.mark.parametrize(
    "markup",
    [
        '<a href="https://example.test/">open</a>',
        '<a href="../reports/other.md">file</a>',
        '<a href="&#104;ttps://example.test/">open</a>',
        '<a href="#missing">broken</a>',
        '<a href="#main" ping="//example.test/">open</a>',
        '<img src="//example.test/a">',
        '<link rel="preconnect" href="https://example.test">',
        '<meta http-equiv="refresh" content="0">',
        '<script src="results.js"></script>',
        "<script>void 0;</script>",
        '<button onclick="void 0">Go</button>',
        '<base href="//example.test">',
    ],
)
def test_reject_unplanned_navigation_assets_or_code(markup):
    with pytest.raises(ValueError):
        lab.package(HTML.replace("</main>", markup + "</main>"), CSS, DATA, JS)


@pytest.mark.parametrize(
    "css,data,script",
    [
        ("</STYLE>", DATA, JS),
        ("@import 'extra.css';", DATA, JS),
        ("body{background:url(https://example.test)}", DATA, JS),
        (CSS, 'window.ONCO_LAB = "</ScRiPt>";', JS),
        (CSS, DATA, 'const x = "</script >";'),
        (CSS, DATA, 'fetch("results.json")'),
        (CSS, DATA, 'navigator.sendBeacon("/counts")'),
        (CSS, DATA, 'window.location = "../reports/home.html"'),
        (CSS, DATA, ""),
    ],
)
def test_reject_extra_fetches_and_inline_terminators(css, data, script):
    with pytest.raises(ValueError):
        lab.package(HTML, css, data, script)


def test_verify_rejects_template_or_data_drift_without_rewriting(tmp_path, monkeypatch):
    source, page = tmp_path / "lab-data.js", tmp_path / "OncoPredict.html"
    monkeypatch.setattr(lab, "LAB", source)
    monkeypatch.setattr(lab, "OUTPUT", page)
    monkeypatch.setattr(lab, "analyze", lambda: {"frozen": DATA})
    monkeypatch.setattr(lab, "render", lambda data: data["frozen"])
    for name, value in (("html", HTML), ("css", CSS), ("js", JS)):
        (tmp_path / ("lab." + name)).write_text(value)
    source.write_text(DATA)
    lab.run()
    lab.run(verify=True)
    original = page.read_bytes()
    page.write_bytes(original + b" ")
    with pytest.raises(ValueError, match="differs"):
        lab.run(verify=True)
    source.write_text(DATA + "window.EXTRA = {}")
    with pytest.raises(ValueError, match="aggregate"):
        lab.run()
    assert page.read_bytes() == original + b" "
