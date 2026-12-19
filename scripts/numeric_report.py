"""One disclosure, shared by every PDF, schematic and the sealed manifest."""
from html import escape
import textwrap

from data_forensics import RECEIPT, report


def flowables(run):
    from reportlab.lib.styles import getSampleStyleSheet
    from reportlab.platypus import PageBreak, Paragraph
    styles = getSampleStyleSheet()
    if not (run/RECEIPT).is_file():
        return []
    return [PageBreak(), *(Paragraph(escape(line), styles["BodyText" if i else "Heading2"])
                           for i, line in enumerate(report(run).splitlines()))]


def canvas_pages(canvas, disclosure):
    if not disclosure:
        return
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
        return html
    end = "</body>" if "</body>" in html else "</html>"
    block = '<pre style="white-space:pre-wrap;overflow-wrap:anywhere">' + escape(report(run)) + "</pre>"
    return html.replace(end, block+end)
