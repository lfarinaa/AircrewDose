"""Puts the web site together in website/site: the page and manual of the installed calculator, with the calculation in the browser and the privacy notice of the web site.

Run website/buildModels.py and website/updateWeather.py first; they write the data files."""
import re
import shutil
import sys
from pathlib import Path

websiteFolder = Path(__file__).resolve().parent
sys.path.insert(0, str(websiteFolder.parent / "src"))
from aircrewdose.webPage import manualFigures, manualFile, manualPage, pageFile  # noqa: E402

siteFolder = websiteFolder / "site"
# The browser refuses any connection to another server (Content Security Policy)
policy = "default-src 'none'; connect-src 'self'; img-src 'self'; script-src 'self' 'unsafe-inline'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'"
privacyNotice = """<strong>Your data stays on your device.</strong> The calculation runs in your browser. Your flight, your personal data and the results are not saved, and they are not shared with this web site, third parties, companies or AI models.
<details><summary>Data received by the server</summary><p>GitHub hosts this site. Its server sees that you open the page, and it stores the internet address of visitors for security purposes. Your browser then loads the complete space weather record, which is the same file for every visitor, so the server does not learn the date of your flight. The page blocks connections to all other servers. It sets no cookies and collects no visitor statistics.</p></details>"""
credits = """<p class="soft">This site is free and for non-commercial use. It uses the models PARMA 4 (T. Sato, Japan Atomic Energy Agency; PLOS ONE 10, e0144679, 2015 and PLOS ONE 11, e0160390, 2016), MAIRE+ (University of Surrey, CC BY-NC-SA 4.0, which also covers its table on this site) and CARI-7A through OpenCARI (Apache 2.0). The United States Federal Aviation Administration, the author of CARI-7A, has not reviewed this site. The space weather data are the Kp index (GFZ Potsdam, CC BY 4.0), solar protons and the three-day forecast (National Oceanic and Atmospheric Administration) and the Oulu neutron monitor (Sodankylä Geophysical Observatory) from the Neutron Monitor Database. The airports come from OurAirports. The <a href="https://github.com/lfarinaa/AircrewDose">source code</a> is on GitHub.</p>"""


def replaceOnce(text, pattern, replacement):
    """Replaces the only match of a regular expression; raises ValueError when there is not exactly one."""
    text, count = re.subn(pattern, lambda match: replacement, text, flags=re.DOTALL)
    if count != 1:
        raise ValueError(f"{count} matches of {pattern}")
    return text


def main():
    """Writes the page, the manual and the scripts."""
    siteFolder.mkdir(exist_ok=True)
    head = f'<meta charset="utf-8"><meta http-equiv="Content-Security-Policy" content="{policy}"><meta name="referrer" content="no-referrer">'
    page = replaceOnce(pageFile.read_text(), '<meta charset="utf-8">', head)
    page = replaceOnce(page, r'(?<=<section class="privacy">).*?(?=</section>)', privacyNotice)
    page = replaceOnce(page, '<a href="/manual">', '<a href="manual.html">')
    page = replaceOnce(page, r"</section></main>", credits + "</section></main>")
    page = replaceOnce(page, r"(?<=</main>\n)<script>", '<script src="flightDose.js"></script><script src="loadCalculator.js"></script>\n<script>')
    (siteFolder / "index.html").write_text(page)
    manual = replaceOnce(manualPage(), '<meta charset="utf-8">', head)
    (siteFolder / "manual.html").write_text(replaceOnce(manual, '<a href="/">', '<a href="index.html">'))
    for figure in manualFigures():
        (siteFolder / figure).parent.mkdir(exist_ok=True)
        shutil.copy(manualFile.parent / figure, siteFolder / figure)
    for script in ("flightDose.js", "loadCalculator.js"):
        shutil.copy(websiteFolder / script, siteFolder / script)


if __name__ == "__main__":
    main()
