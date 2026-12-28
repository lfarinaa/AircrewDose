"""The calculator as a web page served on this computer only (address 127.0.0.1)."""
import json
import tempfile
from datetime import datetime
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from .calculator import computeFlightDose
from .flightPath import assumedFlightPath, readFlightPath
from .galacticDose import defaultAircraftMass
from .pilot import Pilot
from .report import resultDictionary

pageFile = Path(__file__).with_name("webPage.html")
largestRequest = 5_000_000  # bytes, room for a path with one point per second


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
        """Sends one response; content is a string."""
        body = content.encode()
        self.send_response(status)
        self.send_header("Content-Type", contentType + "; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        """Serves the page."""
        if self.path == "/":
            self.sendContent(200, "text/html", pageFile.read_text())
        else:
            self.sendContent(404, "text/plain", "Not found")

    def do_POST(self):
        """Computes one flight; problems with the input or the data sources are returned as a message."""
        length = int(self.headers.get("Content-Length", 0))
        if self.path != "/dose" or length > largestRequest or self.headers.get("Content-Type") != "application/json":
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
