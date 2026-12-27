"""Runs bodyDose for a list of bodies, spectra and seeds, several at a time, and skips the runs whose output exists."""
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

studyFolder = Path(__file__).resolve().parent
outputFolder = studyFolder / "output"
processCount = 5  # leaves one of the six cores free


def runOne(job):
    """Runs one job (body name, spectrum name, events, seed) and returns its score file."""
    body, spectrum, eventCount, seed = job
    scoreFile = outputFolder / f"{body}.{spectrum}.{eventCount}.{seed}.csv"
    if not scoreFile.exists():
        temporaryFile = scoreFile.with_suffix(".partial")
        with open(scoreFile.with_suffix(".log"), "w") as logFile:
            subprocess.run([studyFolder / "build" / "bodyDose", outputFolder / f"{body}.body", outputFolder / f"{spectrum}.spectrum", str(eventCount),
                            temporaryFile, str(seed)], check=True, stdout=logFile, stderr=subprocess.STDOUT)
        temporaryFile.rename(scoreFile)
        print(scoreFile.name, flush=True)
    return scoreFile


def runAll(jobs):
    """Runs all the jobs, processCount at a time."""
    with ThreadPoolExecutor(processCount) as executor:
        return list(executor.map(runOne, jobs))
