"""Colours and line styles of every figure of the project (listed in docs/MANUAL.md, "Plot conventions")."""
doseRateColormap = "inferno"  # reserved for dose rates
doseRateStyle = {"color": "black", "linestyle": "-", "linewidth": 3.2}  # totals
altitudeStyle = {"color": "gray", "linestyle": "--", "linewidth": 2.2}
routeStyle = {"color": "cyan", "linestyle": "-", "linewidth": 1.8}  # a colour that inferno does not contain
# Muted colours with their own dash pattern; the page (webPage.html) has the same ones, and lighter versions for a dark background
speciesStyles = {"neutrons": {"color": "#1F4E79", "linestyle": '-'},
                 "protons": {"color": "#9C2F2F", "linestyle": (0, (6, 2.5))},
                 "heavierIons": {"color": "#6B6B6B", "linestyle": (0, (1.5, 2))},
                 "muons": {"color": "#7A5C1E", "linestyle": (0, (8, 2.5, 1.5, 2.5))},
                 "electrons": {"color": "#2F6B4F", "linestyle": '-'},
                 "photons": {"color": "#5E4B8B", "linestyle": (0, (2.5, 3))}}
galacticStyle = {"color": "#1F4E79"}   # dose from galactic cosmic rays
solarStyle = {"color": "#B85C00"}    # dose from solar particles
bodyKindStyles = {"frame": {"color": "#5A5A5A", "marker": "o", "linestyle": "-"}, "fat": {"color": "#8C4A6B", "marker": "s", "linestyle": "--"},
                  "muscle": {"color": "#2F7373", "marker": "^", "linestyle": ":"}}  # ways of adding weight to a body
# Settings of matplotlib for every figure: a full frame with inward major and minor ticks on all sides
figureSettings = {"font.size": 11, "font.family": "sans-serif", "mathtext.fontset": "stixsans", "figure.dpi": 160, "axes.linewidth": 0.9, "legend.frameon": False,
                  "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True,
                  "xtick.major.size": 6, "ytick.major.size": 6, "xtick.minor.size": 3, "ytick.minor.size": 3}
directionStyles = {"eastbound": {"color": "#332288", "marker": "o", "linestyle": "-"}, "westbound": {"color": "#DDAA33", "marker": "D", "linestyle": "--"}}  # flight directions
codeStyles = {"cockpit": {"color": "#1F4E79", "marker": "o", "fillstyle": "full", "linestyle": "-"}, "cari": {"color": "#C04A35", "marker": "^", "fillstyle": "none", "linestyle": "--"}}  # dose codes
