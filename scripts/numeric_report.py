"""One disclosure, shared by every PDF, schematic and the sealed manifest."""
from html import escape
import textwrap
from PIL import Image, ImageColor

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


# The complete vocabulary of the HTML schematics. Anything else could hide or replace the disclosure in a browser.
VOID = {"area", "base", "br", "col", "embed", "hr", "img", "input", "link", "meta", "param", "source", "track", "wbr"}
HEAD_TAGS = {"html", "head", "meta", "title", "style"}
FLOW_TAGS = {"body", "h1", "h2", "h3", "p", "b", "br", "hr", "div", "span", "footer", "pre", "svg"}
SVG_TAGS = {"title", "defs", "marker", "g", "path", "rect", "text"}
ATTRIBUTES = {"style", "lang", "class", "id", "role", "aria-labelledby", "name", "content", "charset", "viewbox",
              "x", "y", "width", "height", "rx", "d", "fill", "stroke", "stroke-width", "text-anchor", "transform",
              "marker-end", "markerwidth", "markerheight", "refx", "refy", "orient"}


def visible_html(source, expected):
    """Only accept the static disclosure format emitted by schematic()."""
    import re
    from html.parser import HTMLParser

    # Comments, raw control bytes and loosely quoted tags are where html.parser and a browser disagree.
    # Reporters emit none of them, so every "<" must open a canonical tag.
    if re.search(r"[\x00-\x08\x0b\x0c\x0e-\x1f]", source):
        raise ValueError("control character in HTML")
    markup = re.sub(r"\A[ \t\n\f\r]*<!doctype html>", "", source, flags=re.I)
    if "<" in re.sub(r"""<[a-zA-Z][a-zA-Z0-9]*(?:[ \t\n\f\r]+[a-zA-Z][a-zA-Z0-9-]*="[^"<>]*")*[ \t\n\f\r]*/?>|</[a-zA-Z][a-zA-Z0-9]*[ \t\n\f\r]*>""",
                     "", markup):
        raise ValueError("ambiguous HTML markup")

    class Disclosure(HTMLParser):
        def __init__(self):
            super().__init__()
            self.stack = []
            self.blocks = []
            self.styles = []
            self.sheet = []
            self.flow = False

        def handle_starttag(self, tag, attrs):
            if len(dict(attrs)) != len(attrs):
                raise ValueError("duplicate HTML attribute")
            attrs = dict(attrs)
            inside = "svg" in self.stack
            allowed = SVG_TAGS if inside else FLOW_TAGS if self.flow else HEAD_TAGS | FLOW_TAGS
            if tag not in allowed or set(attrs) - ATTRIBUTES or (self.stack and self.stack[-1] in ("title", "pre")):
                raise ValueError(f"unverified disclosure markup {tag}")
            if "transform" in attrs and tag != "g" or attrs.get("charset", "utf-8").lower() != "utf-8":
                raise ValueError("unverified disclosure attribute")
            self.flow = self.flow or tag in FLOW_TAGS
            self.styles.append(attrs.get("style") or "")
            if tag in VOID:
                return
            if tag in ("html", "body", "pre"):
                if set(attrs) - {"style","lang","class","id"}:
                    raise ValueError("hidden disclosure")
            if tag == "pre":
                if self.stack not in (["html"], ["html","body"], ["body"], []):
                    raise ValueError("unverified disclosure ancestor")
                self.blocks.append([])
            self.stack.append(tag)

        def handle_startendtag(self, tag, attrs):
            # A browser ignores "/" on any other HTML element and leaves it open. SVG elements do close.
            if tag not in VOID and "svg" not in self.stack:
                raise ValueError(f"self-closing {tag} stays open in a browser")
            self.handle_starttag(tag, attrs)
            if tag not in VOID:
                self.stack.pop()

        def handle_endtag(self, tag):
            if not self.stack or self.stack[-1] != tag:
                raise ValueError("malformed disclosure tree")
            self.stack.pop()
            if tag == "style":
                data = "".join(self.sheet)
                # Nested rules and quoted braces would hide a declaration from the pattern below.
                if re.search(r"[@\\\"']|/\*", data) or re.search(r"[{}]", re.sub(r"\{[^{}]*\}", "", data)):
                    raise ValueError("unsupported stylesheet")
                self.styles.extend(re.findall(r"\{([^{}]*)\}", data))
                self.sheet = []

        def handle_data(self, data):
            if self.stack and self.stack[-1] == "style":
                self.sheet.append(data)
            elif data.strip() and self.stack and self.stack[-1] in ("html", "body"):
                self.flow = True
            if self.stack and self.stack[-1] == "pre":
                self.blocks[-1].append(data)

    parser = Disclosure()
    parser.feed(source)
    parser.close()
    if parser.stack or len(parser.blocks)!=1 or "".join(parser.blocks[0]) != expected:
        raise ValueError("missing numeric disclosure in HTML")
    # Reject unrecognized CSS rather than emulating a browser cascade. All
    # selectors, including class and inherited rules, must be safe.
    safe = {"white-space:pre-wrap", "overflow-wrap:anywhere", "max-width:100%",
            "margin:4%auto", "margin:6vwauto", "padding:04vw", "padding:1em0",
            "max-width:920px", "max-width:870px", "background:#fff", "color:#153047",
            "color:#122f46", "color:#006e67", "font:18pxsystem-ui","font:18px/1.5system-ui",
            "font-size:18px","font-weight:bold","font-weight:700","line-height:1.15",
            "border-top:3pxsolid#006e67","width:100%","height:auto","fill:#fff",
            "fill:#153047","fill:#122f46","fill:#006e67"}
    for style in parser.styles:
        if set(re.sub(r"\s+", "", style.lower()).split(";")) - safe - {""}:
            raise ValueError("hidden or unsupported disclosure styling")


def contrast(rgb):
    """WCAG 2 contrast ratio of an 8-bit colour against white paper."""
    parts = [v/255 for v in rgb[:3]]
    r, g, b = (v/12.92 if v <= .04045 else ((v+.055)/1.055)**2.4 for v in parts)
    return 1.05/(.2126*r+.7152*g+.0722*b+.05)


MIN_CONTRAST = 4.5
PDF_FONTS = {"Helvetica", "Helvetica-Bold", "Helvetica-Oblique", "Helvetica-BoldOblique",
             "Courier", "Courier-Bold", "Courier-Oblique", "Courier-BoldOblique",
             "Times-Roman", "Times-Bold", "Times-Italic", "Times-BoldItalic"}


def check_fonts(listing):
    """Only standard text fonts prove which character a glyph shows. An embedded or remapped font can claim any text."""
    import re
    for line in listing.splitlines()[2:]:
        row = re.fullmatch(r"(\S+)\s+Type 1\s+(WinAnsi|MacRoman|Standard)\s+(yes|no)\s+(yes|no)\s+(yes|no)\s+\d+\s+\d+\s*", line)
        if not row or row[1] not in PDF_FONTS or row.group(3,4,5) != ("no","no","no"):
            raise ValueError(f"unverified disclosure font {' '.join(line.split())[:60]}")


def painted_glyphs(svg):
    """Bounding boxes of every glyph that Cairo paints. Reject faint, translucent or stacked glyphs."""
    import re
    link = "{http://www.w3.org/1999/xlink}href"
    outlines = {}
    for group in svg.iterfind(".//{*}defs//{*}g[@id]"):
        points = [float(v) for path in group.iterfind("{*}path") for v in re.findall(r"-?\d+(?:\.\d+)?", path.get("d", ""))]
        if points:
            outlines["#"+group.get("id")] = (min(points[::2]), min(points[1::2]), max(points[::2]), max(points[1::2]))
    boxes = []

    def walk(node, fill, opacity):
        if node.tag.endswith("}defs"):
            return
        fill = node.get("fill", fill)
        opacity *= float(node.get("fill-opacity", "1"))*float(node.get("opacity", "1"))
        if node.tag.endswith("}use") and node.get(link) in outlines:
            rgb = re.fullmatch(r"rgb\(([\d.]+)%, ([\d.]+)%, ([\d.]+)%\)", fill or "")
            if not rgb or opacity < .999 or node.get("transform") or contrast(
                    [float(v)*2.55 for v in rgb.groups()]) < MIN_CONTRAST:
                raise ValueError("low-contrast text on disclosure page")
            x, y, box = float(node.get("x", "0")), float(node.get("y", "0")), outlines[node.get(link)]
            boxes.append((box[1]+y, box[0]+x, box[3]+y, box[2]+x))
        for child in node:
            walk(child, fill, opacity)
    walk(svg, None, 1.)
    boxes.sort()
    for i, (top, left, bottom, right) in enumerate(boxes):
        for top2, left2, bottom2, right2 in boxes[i+1:]:
            if top2 >= bottom:
                break
            shared = max(0, min(bottom,bottom2)-top2)*max(0, min(right,right2)-max(left,left2))
            if shared > .35*min((bottom-top)*(right-left), (bottom2-top2)*(right2-left2)):
                raise ValueError("overlapping glyphs on disclosure page")
    return boxes


def visible_pdf(path, expected):
    """Poppler interprets graphics state, transforms and Tr. Never request hidden text."""
    import io
    import math
    import re
    import subprocess
    import xml.etree.ElementTree as ET

    def render(args):
        try:
            return subprocess.run(args,capture_output=True,check=True,timeout=30).stdout
        except (subprocess.SubprocessError,OSError) as exc:
            raise ValueError("cannot inspect PDF drawing operations") from exc

    xml = render(["pdftohtml","-xml","-i","-zoom","2","-stdout",str(path)])
    try:
        pages = ET.fromstring(xml)
    except ET.ParseError as exc:
        raise ValueError("malformed PDF drawing data") from exc
    fonts, spans, parts = {}, [], []
    offset = 0
    for page in pages.iter("page"):
        fonts.update({f.get("id"):f for f in page.findall("fontspec")})
        for item in page.findall("text"):
            word = "".join("".join(item.itertext()).split())
            if word:
                spans.append((offset,offset+len(word),page.get("number"),item,fonts[item.get("font")]))
                offset += len(word)
                parts.append(word)
    text = "".join(parts)
    start, required = 0, {}
    for line in expected.splitlines():
        token = "".join(line.split())
        if not token:
            continue
        pos = text.find(token,start)
        if pos < 0:
            raise ValueError("missing numeric disclosure in visible PDF drawing operations")
        start = pos+len(token)
        for left,right,page,item,font in spans:
            if right > pos and left < start:
                required.setdefault(page, set()).add((item,font))
    # Compare against a second, word-level representation. The same disclosure
    # must occur on the same pages even if Poppler wraps a long identifier.
    bbox = render(["pdftotext","-bbox-layout",str(path),"-"])
    try:
        layout = ET.fromstring(bbox)
    except ET.ParseError as exc:
        raise ValueError("invalid PDF word layout") from exc
    words, stream, offset = [], [], 0
    for index, node in enumerate(layout.findall(".//{*}page"),1):
        if str(index) not in required:
            continue
        for word in node.iterfind(".//{*}word"):
            token = "".join((word.text or "").split())
            if token:
                words.append((offset,offset+len(token),str(index),word))
                stream.append(token)
                offset += len(token)
    stream = "".join(stream)
    boxes = {page:[] for page in required}
    start = cursor = 0
    for line in expected.splitlines():
        token = "".join(line.split())
        if not token:
            continue
        pos = stream.find(token,start)
        if pos < 0:
            raise ValueError("missing disclosure word in PDF layout")
        start = pos+len(token)
        while cursor < len(words) and words[cursor][0] < start:
            _,end,page,word = words[cursor]
            if end > pos:
                boxes[page].append(tuple(float(word.get(k)) for k in ("xMin","yMin","xMax","yMax")))
            cursor += 1

    for page, items in required.items():
        for item,font in items:
            rgb = ImageColor.getrgb(font.get("color"))
            if float(font.get("size")) < 12 or contrast(rgb) < MIN_CONTRAST or int(item.get("height"))<10:
                raise ValueError("invisible PDF disclosure drawing")
        if not boxes[page]:
            raise ValueError("missing PDF disclosure coordinates")
        check_fonts(render(["pdffonts","-f",page,"-l",page,str(path)]).decode("utf8","replace"))

        # Interpret the page content stream through Cairo. Reporters dedicate
        # these pages to text, with optional horizontal header/footer rules.
        # Reject body paint even if a grey mask supplies plausible raster ink.
        try:
            svg = ET.fromstring(render(["pdftocairo","-svg","-f",page,"-l",page,str(path),"-"]))
        except ET.ParseError as exc:
            raise ValueError("invalid PDF paint stream") from exc
        # Each painted glyph must also be extracted text, so nothing is drawn without being read.
        shown = render(["pdftotext","-f",page,"-l",page,"-enc","UTF-8",str(path),"-"]).decode("utf8")
        if len(painted_glyphs(svg)) != len("".join(shown.split())):
            raise ValueError("painted glyphs differ from extracted disclosure text")
        low = min(box[1] for box in boxes[page])
        high = max(box[3] for box in boxes[page])
        for group in svg:
            if group.tag.endswith("}defs"):
                continue
            for node in group.iter():
                tag = node.tag.split("}")[-1]
                if tag == "g":
                    continue
                if tag == "use" and node.get("{http://www.w3.org/1999/xlink}href","").startswith("#glyph"):
                    continue
                if tag == "path":
                    path_data = node.get("d","")
                    coords = [float(v) for v in re.findall(r"-?\d+(?:\.\d+)?",path_data)]
                    matrix = node.get("transform","matrix(1,0,0,1,0,0)")
                    if not re.fullmatch(r"matrix\([0-9., \-]+\)",matrix):
                        raise ValueError("unverified disclosure transform")
                    a,b,c,d,tx,ty = map(float,matrix[7:-1].split(","))
                    ys = [b*x+d*y+ty for x,y in zip(coords[::2],coords[1::2])]
                    stroke = float(node.get("stroke-width","0"))*math.hypot(b,d)
                    if (ys and re.fullmatch(r"[MLZ0-9. \-]+",path_data) and max(ys)-min(ys)+stroke <= 4
                            and (max(ys)+stroke+2 < low or min(ys)-stroke-2 > high)):
                        continue
                raise ValueError("non-text paint on disclosure region")

        data = render(["pdftoppm","-f",page,"-l",page,"-singlefile","-r","144","-gray",str(path)])
        with Image.open(io.BytesIO(data)) as raster:
            for left,top,right,bottom in boxes[page]:
                x,y = math.floor(2*left),math.floor(2*top)
                x2,y2 = math.ceil(2*right),math.ceil(2*bottom)
                if x<0 or y<0 or x2>raster.width or y2>raster.height or x2<=x or y2<=y:
                    raise ValueError("off-page disclosure word")
                histogram = raster.crop((x,y,x2,y2)).histogram()
                # Generated disclosures use dark glyphs on white. Require both
                # foreground and paper within each individual word or value.
                if sum(histogram[:175]) < max(3,(x2-x)*.35) or sum(histogram[225:]) < (x2-x):
                    raise ValueError("no visible ink for PDF disclosure word")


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
        visible_pdf(path,expected)
    elif media == "html":
        source = path.read_text()
        visible_html(source,expected)
        if "<body" in source.lower():
            body = re.search(r"<body(?=[ \t\n\f\r>])[^>]*>.*?</body[ \t\n\f\r]*>", source, re.I | re.S)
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
