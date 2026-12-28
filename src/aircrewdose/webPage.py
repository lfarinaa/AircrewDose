"""The calculator as a web page served on this computer only (address 127.0.0.1)."""
import html
import json
import re
import tempfile
from datetime import datetime
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from .calculator import computeFlightDose
from .flightPath import assumedFlightPath, readFlightPath
from .galacticDose import defaultAircraftMass
from .paths import repositoryFolder
from .pilot import Pilot
from .report import resultDictionary

pageFile = Path(__file__).with_name("webPage.html")
manualFile = repositoryFolder / "docs" / "MANUAL.md"
figurePattern = re.compile(r'<img src="(figures/\w+\.png)" alt="([^"]*)"')  # a figure in the manual, with its address and its description
# The browser refuses any connection of the page to another computer (Content Security Policy)
securityPolicy = "default-src 'none'; connect-src 'self'; img-src 'self'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; base-uri 'none'; form-action 'none'"
localNames = ("127.0.0.1", "localhost")  # names under which the page may be asked for, so that no other web site can reach it
largestRequest = 5_000_000  # bytes, room for a path with one point per second


def manualFigures():
    """Addresses of the figures in the manual, relative to the manual."""
    return [figure[1] for figure in figurePattern.finditer(manualFile.read_text())]


def manualPage():
    """The manual (docs/MANUAL.md) as a web page: headings, tables, lists, bold text, code, figures, web addresses and paragraphs. Links to other files are shown as text."""
    lines, inTable, inList = [], False, False
    for line in manualFile.read_text().splitlines():
        figure = figurePattern.search(line)
        if figure:
            lines.append(f'<img src="{figure[1]}" alt="{html.escape(figure[2])}">')
            continue
        text = re.sub(r"&lt;(https://\S+?)&gt;", r'<a href="\1">\1</a>', html.escape(line, quote=False))
        text = re.sub(r"^  - ", "- ", text)  # an indented item becomes an item of the same list
        text = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", re.sub(r"`(.+?)`", r"<code>\1</code>", re.sub(r"\[(.+?)\]\(.+?\)", r"\1", text)))
        isRow, isItem = text.startswith("|"), text.startswith("- ")
        lines += ["<table>"] * (isRow and not inTable) + ["</table>"] * (inTable and not isRow) + ["<ul>"] * (isItem and not inList) + ["</ul>"] * (inList and not isItem)
        inTable, inList = isRow, isItem
        if isRow:
            if not set(text) <= set("|- "):
                lines.append("<tr>" + "".join(f"<td>{cell.strip()}</td>" for cell in text.strip("|").split("|")) + "</tr>")
        elif isItem:
            lines.append(f"<li>{text[2:]}</li>")
        elif text.startswith("#"):
            level = len(text) - len(text.lstrip("#"))
            lines.append(f"<h{level}>{text.lstrip('# ')}</h{level}>")
        elif text:
            lines.append(f"<p>{text}</p>")
    style = "body{font:16px/1.55 system-ui,sans-serif;max-width:820px;margin:32px auto;padding:0 16px;color-scheme:light dark}img{max-width:100%}td{border:1px solid #8886;padding:5px 9px}table{border-collapse:collapse}"
    return f'<!DOCTYPE html><html lang="en"><meta charset="utf-8"><title>Manual</title><style>{style}</style><p><a href="/">Back to the calculator</a></p>' + "\n".join(lines)


def doseFromRequest(request):
    """Computes the result dictionary of the flight described by the form fields in request (a dictionary)."""
    number = lambda name: float(request[name]) if request.get(name) not in (None, "") else None
    if request.get("pathCsv"):
        with tempfile.NamedTemporaryFile("w", suffix=".csv") as pathFile:
            pathFile.write(request["pathCsv"])
            pathFile.flush()
            path = readFlightPath(pathFile.name)
    else:
        path = assumedFlightPath(request["departure"], request["arrival"], datetime.fromisoformat(request["time"]), number("duration"), number("level"))
    pilot = Pilot(request.get("sex") or None, bool(request.get("pregnant")), number("height"), number("weight"))
    return resultDictionary(computeFlightDose(path, pilot, number("mass") or defaultAircraftMass))


class CalculatorHandler(BaseHTTPRequestHandler):
    """Serves the page (GET /) and the calculation (POST /dose, JSON in and out)."""

    def sendContent(self, status, contentType, content):
        """Sends one response; content is a string, or bytes for a figure."""
        body = content if isinstance(content, bytes) else content.encode()
        self.send_response(status)
        self.send_header("Content-Type", contentType if isinstance(content, bytes) else contentType + "; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Content-Security-Policy", securityPolicy)
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def isLocal(self):
        """Whether the request names this computer as its host."""
        return self.headers.get("Host", "").rsplit(":", 1)[0] in localNames

    def do_GET(self):
        """Serves the page, the manual and its figures."""
        if not self.isLocal():
            self.sendContent(403, "text/plain", "Only available on this computer")
        elif self.path == "/":
            self.sendContent(200, "text/html", pageFile.read_text())
        elif self.path == "/manual":
            self.sendContent(200, "text/html", manualPage())
        elif self.path[1:] in manualFigures():
            self.sendContent(200, "image/png", (manualFile.parent / self.path[1:]).read_bytes())
        else:
            self.sendContent(404, "text/plain", "Not found")

    def do_POST(self):
        """Computes one flight; problems with the input or the data sources are returned as a message."""
        length = int(self.headers.get("Content-Length", 0))
        if not self.isLocal() or self.path != "/dose" or length > largestRequest or self.headers.get("Content-Type") != "application/json":
            self.sendContent(400, "text/plain", "Bad request")
            return
        try:
            self.sendContent(200, "application/json", json.dumps(doseFromRequest(json.loads(self.rfile.read(length)))))
        except (ValueError, KeyError, RuntimeError) as problem:
            self.sendContent(422, "application/json", json.dumps({"error": str(problem)}))

    def log_message(self, *arguments):
        """Keeps the terminal quiet."""


def serve(port):
    """Serves the calculator until interrupted."""
    server = ThreadingHTTPServer(("127.0.0.1", port), CalculatorHandler)
    print(f"The calculator is at http://127.0.0.1:{port} (stop it with Ctrl+C)", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        server.server_close()
