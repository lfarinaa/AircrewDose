"""Fits how the dose changes with body size and writes data/bodySizeFactors.csv, which the calculator reads.

The ratio of the weighted dose of a body to that of the reference body of the same sex is modelled as f = (s / s_ref)^q, where
  - s is the mass over the height of the body (kg/cm), which measures its thickness,
  - s_ref is the same quantity for the ICRP reference body,
  - q is the size exponent (dimensionless, negative when a larger body is better shielded), fitted for each way of adding weight:
    all tissues together (frame), fat under the skin (fat) and muscle under the skin (muscle).
Both sexes share q, and each has its own free normalisation. Doses come from studyBodies.py, mid-latitude spectrum at 35 000 ft."""
from pathlib import Path

import numpy as np
import pandas as pd

from buildBody import referenceBodies

studyFolder = Path(__file__).resolve().parent
kinds = {"frame": ["girth"], "fat": ["fat", "fatLayer"], "muscle": ["muscleLayer"]}


def fitExponent(table, kind):
    """Weighted least-squares size exponent of one kind of body: value, statistical uncertainty, chi-square and degrees of freedom."""
    method = table["method"].where(table["method"] != "layer", table["body"].str.split(".").str[1])
    selected = table[method.isin([*kinds[kind], "reference"])]
    reference = selected["sex"].map(lambda sex: referenceBodies[sex]["mass"] / referenceBodies[sex]["height"])
    logSize = np.log(selected["mass"] / selected["height"] / reference)
    design = np.column_stack([selected["sex"] == "male", selected["sex"] == "female", logSize]).astype(float)
    weights = (selected["doseRate"] / selected["doseRateUncertainty"]).to_numpy()
    covariance = np.linalg.inv((design * weights[:, None] ** 2).T @ design)
    parameters = covariance @ (design.T @ (np.log(selected["doseRate"]).to_numpy() * weights**2))
    residuals = (np.log(selected["doseRate"]).to_numpy() - design @ parameters) * weights
    return parameters[2], np.sqrt(covariance[2, 2]), float(residuals @ residuals), len(selected) - 3


if __name__ == "__main__":
    doses = pd.read_csv(studyFolder / "bodyDoses.sizes.csv")
    rows = [dict(zip(["kind", "exponent", "uncertainty", "chiSquare", "degreesOfFreedom"], (kind, *fitExponent(doses, kind)))) for kind in kinds]
    factors = pd.DataFrame(rows).round(4)
    factors.to_csv(studyFolder.parent / "data" / "bodySizeFactors.csv", index=False)
    print(factors.to_string(index=False))
