"""One disclosure, shared by every PDF, schematic and the sealed manifest."""
from html import escape
import textwrap

from data_forensics import RECEIPT, report


def flowables(run):
    from reportlab.lib.styles import getSampleStyleSheet
    from reportlab.platypus import PageBreak, Paragraph
    styles = getSampleStyleSheet()
    if not (run/RECEIPT).is_file():
        raise ValueError("missing numeric receipt")
    return [PageBreak(), *(Paragraph(escape(line), styles["BodyText" if i else "Heading2"])
                           for i, line in enumerate(report(run).splitlines()))]


def canvas_pages(canvas, disclosure):
    if not disclosure:
        raise ValueError("missing numeric disclosure")
    y = 0
    title, *lines = disclosure.splitlines()
    for line in lines:
        for part in textwrap.wrap(line, width=88):
            if y < 54:
                if y:
                    canvas.showPage()
                canvas.setFont("Helvetica-Bold", 15)
                canvas.drawString(44, 732, title)
                canvas.setFont("Courier", 9)
                y = 698
            canvas.drawString(44, y, part)
            y -= 14
    canvas.showPage()


def schematic(run, html):
    if not (run/RECEIPT).is_file():
        raise ValueError("missing numeric receipt")
    end = "</body>" if "</body>" in html else "</html>"
    if end not in html:
        raise ValueError("missing HTML body")
    block = '<pre style="white-space:pre-wrap;overflow-wrap:anywhere;max-width:100%">' + escape(report(run)) + "</pre>"
    return html.replace(end, block+end)


def html_text(source):
    from html.parser import HTMLParser

    class Visible(HTMLParser):
        def __init__(self):
            super().__init__()
            self.hidden = []
            self.parts = []

        def handle_starttag(self, tag, attrs):
            attrs = dict(attrs)
            style = (attrs.get("style") or "").lower().replace(" ", "")
            if tag in ("head", "style", "script", "template", "title", "noscript") or "hidden" in attrs or any(
                    x in style for x in ("display:none","visibility:hidden","opacity:0","font-size:0")):
                self.hidden.append(tag)

        def handle_endtag(self, tag):
            if self.hidden and self.hidden[-1] == tag:
                self.hidden.pop()

        def handle_data(self, data):
            if not self.hidden:
                self.parts.append(data)
    parser = Visible()
    parser.feed(source)
    parser.close()
    return "\n".join(parser.parts)


def report_prose(path, media, expected):
    """Match every disclosure line in order, allowing line wrapping and running footers."""
    import re
    import subprocess
    if media == "pdf":
        try:
            proc = subprocess.run(["pdftotext", "-layout", "-enc", "UTF-8", str(path), "-"],
                                  capture_output=True, timeout=30)
        except subprocess.TimeoutExpired as exc:
            raise ValueError(f"PDF text extraction timed out for {path.name}") from exc
        if proc.returncode:
            raise ValueError(f"unreadable report {path.name}")
        text = proc.stdout.decode("utf8")
    elif media == "html":
        source = path.read_text()
        if re.search(r"pre\s*\{[^}]*(display\s*:\s*none|overflow\s*:\s*hidden|visibility\s*:\s*hidden)",source,re.I):
            raise ValueError("hidden disclosure")
        if "<body" in source.lower():
            body = re.search(r"<body\b[^>]*>.*?</body>", source, re.I | re.S)
            if not body:
                raise ValueError("malformed report body")
            source = body.group()
        text = html_text(source)
    else:
        raise ValueError("unknown report type")
    start = 0
    pieces = []
    for line in expected.splitlines():
        if not line.strip():
            continue
        pattern = r"\s*".join(map(re.escape, "".join(line.split())))
        match = re.compile(pattern).search(text, start)
        if not match:
            raise ValueError(f"missing numeric disclosure in {path.name}: {line[:64]}")
        pieces.append(text[start:match.start()])
        start = match.end()
    pieces.append(text[start:])
    return " ".join(pieces)


def verify_reports(run, folder, specs):
    import audit_claims
    from data_forensics import require
    expected = report(run)
    full = folder/"numeric_integrity.txt"
    require(full.is_file() and not full.is_symlink() and full.read_text() == report(run,full=True),
            "missing full disclosure")
    embedded = []
    for spec in specs:
        path = folder/spec["file"]
        require(path.is_file() and not path.is_symlink(), "invalid report")
        embedded.append((path.name,report_prose(path,spec["media_type"],expected)))
    errors = audit_claims.numeric_errors(run, embedded, staging=folder)
    require(not errors, " / ".join(errors[:5]))
