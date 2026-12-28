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
# Settings of matplotlib for every figure: a full frame with inward major and minor ticks on all sides
figureSettings = {"font.size": 11, "font.family": "sans-serif", "mathtext.fontset": "stixsans", "figure.dpi": 160, "axes.linewidth": 0.9, "legend.frameon": False,
                  "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True,
                  "xtick.major.size": 6, "ytick.major.size": 6, "xtick.minor.size": 3, "ytick.minor.size": 3}
directionStyles = {"eastbound": {"color": "#332288", "marker": "o", "linestyle": "-"}, "westbound": {"color": "#DDAA33", "marker": "D", "linestyle": "--"}}  # flight directions
