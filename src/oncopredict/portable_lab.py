"""Package the aggregate simulation lab as one offline page with hash-locked assets."""

import argparse
import base64
import hashlib
import re
from html.parser import HTMLParser

from .blend_analysis import analyze
from .lab import LAB, render
from .pretraining import require
from .synthetic import ROOT

OUTPUT = ROOT / "reports/OncoPredict.html"


def _digest(text):
    return "'sha256-" + base64.b64encode(hashlib.sha256(text.encode()).digest()).decode() + "'"


class _Offline(HTMLParser):
    """Catch template drift, unbundled resources and broken fragment links."""

    def __init__(self):
        super().__init__()
        self.ids = set()
        self.fragments = set()
        self.blocks = []

    def handle_starttag(self, tag, attrs):
        require(len(dict(attrs)) == len(attrs), "Duplicate lab attribute")
        require(tag not in {"base", "iframe", "object", "embed", "form"}, "Unexpected lab element")
        if tag in ("script", "style"):
            require(not attrs, "Unexpected inline attributes")
            self.blocks.append(tag)
        if tag == "link":
            require(dict(attrs) == {"rel": "icon", "href": "data:,"}, "Unbundled lab resource")
            return
        for name, value in attrs:
            if name == "id":
                require(value and value not in self.ids, "Duplicate or empty ID")
                self.ids.add(value)
            elif name == "href":
                require(tag == "a" and value and value.startswith("#"), "Nonlocal lab link")
                self.fragments.add(value[1:])
            elif name == "http-equiv":
                require(tag == "meta" and value == "Content-Security-Policy", "Unexpected header")
                self.blocks.append("csp")
            else:
                require(
                    name
                    not in {"style", "src", "srcset", "xlink:href", "ping", "formaction", "poster"}
                    and not name.startswith("on")
                    and not re.search(r"url\s*\(", value or "", re.IGNORECASE),
                    "Unexpected lab resource or inline handler",
                )


def package(html, css, data, script):
    """Inline trusted local source code, preserving the exact bytes used in CSP hashes."""
    # The HTML parser folds CRLF and CR to LF before CSP validation.
    css, data, script = (s.replace("\r\n", "\n").replace("\r", "\n") for s in (css, data, script))
    for text in (css, data, script):
        require(text.strip() and "\0" not in text, "Invalid lab asset")
        require(
            not re.search(r"</?(?:style|script)|<!--", text, re.IGNORECASE),
            "Unsafe inline boundary",
        )
    require(not re.search(r"@import|url\s*\(", css, re.IGNORECASE), "External CSS resource")
    # Catch common accidental network dependencies in the project's own JS.
    # The CSP remains responsible for enforcing the resource policy at runtime.
    require(
        not re.search(
            r"\b(?:fetch|XMLHttpRequest|WebSocket|EventSource|sendBeacon|import)\s*\("
            r"|\b(?:window|document)\.(?:location|open)\b|https?://",
            script.replace("http://www.w3.org/2000/svg", ""),
            re.IGNORECASE,
        ),
        "Unexpected navigation or network dependency in lab script",
    )
    policy = (
        f"default-src 'none'; script-src {_digest(data)} {_digest(script)}; "
        f"style-src {_digest(css)}; img-src data:; connect-src 'none'; "
        "base-uri 'none'; form-action 'none'"
    )
    html, n = re.subn(
        r'<meta http-equiv="Content-Security-Policy" content="[^"]*">',
        f'<meta http-equiv="Content-Security-Policy" content="{policy}">',
        html,
    )
    require(n == 1, "Expected a single lab security policy")
    for name in ("lab-data.js", "lab.js"):
        tag = f'<script defer src="{name}"></script>'
        require(html.count(tag) == 1, "Missing or duplicate lab script")
        html = html.replace(tag, "")
    stylesheet = '<link rel="stylesheet" href="lab.css">'
    require(html.count(stylesheet) == html.count("</body>") == 1, "Lab template changed")
    html = html.replace('href="index.html"', 'href="#main"')
    html = html.replace("OncoPredict study home", "OncoPredict simulation lab")
    html = html.replace(">Study home</a>", ">Back to top</a>")
    html = html.replace(
        "The explorer needs JavaScript and the local simulation summary. Read the "
        '<a href="../reports/BLEND.md">validation report</a> for the results.',
        "Open this file in a browser with JavaScript enabled. "
        "The simulated results are included in this file.",
    )
    for source, fragment, label in (
        ("BLEND", "decision", "Study decision"),
        ("LEADS", "conditions", "Simulation conditions"),
        ("DECOMPOSITION", "curves", "Learning curves"),
    ):
        html = re.sub(
            rf'<a href="\.\./reports/{source}\.md">[^<]*</a>',
            f'<a href="#{fragment}">{label}</a>',
            html,
        )
    html = html.replace(stylesheet, f"<style>{css}</style>")
    html = html.replace("</body>", f"<script>{data}</script>\n<script>{script}</script>\n</body>")
    audit = _Offline()
    audit.feed(html)
    audit.close()
    require(audit.blocks == ["csp", "style", "script", "script"], "Unexpected inline lab assets")
    require(audit.fragments <= audit.ids, "Broken local lab link")
    return html.encode()


def run(verify=False):
    data = render(analyze())
    require(LAB.read_bytes() == data.encode(), "Stale or modified aggregate lab data")
    contents = [
        (LAB.parent / f"lab.{suffix}").read_text(encoding="utf-8")
        for suffix in ("html", "css", "js")
    ]
    html, css, script = contents
    page = package(html, css, data, script)
    if verify:
        require(OUTPUT.read_bytes() == page, "Portable lab differs from verified inputs")
    else:
        OUTPUT.write_bytes(page)
    print("Verified" if verify else "Packaged", OUTPUT.name, f"({len(page):,} bytes)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    run(parser.parse_args().verify)
