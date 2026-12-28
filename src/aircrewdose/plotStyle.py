"""Colours and line styles of every figure of the project (listed in docs/MANUAL.md, "Plot conventions")."""
doseRateColormap = "inferno"  # reserved for dose rates
doseRateStyle = {"color": "tab:blue", "linestyle": "-", "linewidth": 2}
altitudeStyle = {"color": "gray", "linestyle": "--", "linewidth": 1.3}
routeStyle = {"color": "cyan", "linestyle": "-", "linewidth": 1.8}  # a colour that inferno does not contain
speciesColors = {"neutrons": "#4477AA", "protons": "#EE6677", "heavierIons": "#AA3377", "muons": "#CCBB44", "electrons": "#228833",
                 "photons": "#66CCEE"}  # Paul Tol's bright colour-blind-safe set, https://personal.sron.nl/~pault/
galacticStyle = {"color": "tab:blue"}   # dose from galactic cosmic rays
solarStyle = {"color": "tab:orange"}    # dose from solar particles
bodyKindStyles = {"frame": {"color": "#4477AA", "marker": "o", "linestyle": "-"}, "fat": {"color": "#EE6677", "marker": "s", "linestyle": "--"},
                  "muscle": {"color": "#228833", "marker": "^", "linestyle": ":"}}  # ways of adding weight to a body
