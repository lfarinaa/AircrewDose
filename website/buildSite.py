"""Puts the web site together in website/site: the page and manual of the installed calculator, with the calculation in the browser and the privacy notice of the web site.

Run website/buildModels.py and website/updateWeather.py first; they write the data files."""
import re
import shutil
import sys
from pathlib import Path

websiteFolder = Path(__file__).resolve().parent
sys.path.insert(0, str(websiteFolder.parent / "src"))
from aircrewdose.webPage import manualPage, pageFile  # noqa: E402

siteFolder = websiteFolder / "site"
# The browser refuses any connection to another server (Content Security Policy)
policy = "default-src 'none'; connect-src 'self'; script-src 'self' 'unsafe-inline'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'"
privacyNotice = """<strong>Your data stays on your device.</strong> The airports, date, flight path, sex, height, weight, company dose and results are processed only in your browser and are not saved. They are not sent to this web site and not shared with any third party, company or AI model.
<details><summary>What this web site does see</summary><p>Like any web site, its server sees your internet address and that you opened the page. The page then loads the same files for everybody, with the complete space weather record, so that not even the date you look up is known. Your browser is told to refuse connections to any other server. There are no cookies and no visitor statistics on this page.</p></details>"""
credits = """<p class="soft">Free, for non-commercial use. Models and data: PARMA 4 (T. Sato, Japan Atomic Energy Agency), MAIRE+ (University of Surrey, CC BY-NC-SA 4.0; its table on this site has the same licence), OpenCARI (Apache 2.0) with the CARI-7A model of the United States Federal Aviation Administration, which has not reviewed this site, Kp index (GFZ Potsdam, CC BY 4.0), solar protons (National Oceanic and Atmospheric Administration), Oulu neutron monitor (Sodankylä Geophysical Observatory) through the Neutron Monitor Database, airports (OurAirports).</p>"""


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
    for script in ("flightDose.js", "loadCalculator.js"):
        shutil.copy(websiteFolder / script, siteFolder / script)


if __name__ == "__main__":
    main()
