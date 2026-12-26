"""Unrolled cylinder and the change in tension gain along one path family."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ink, teal, red = "#16304A", "#00685E", "#B34421"
b, A = .85, 6.17
x = np.linspace(0., 1., 2049)
a = np.array([.50, .18, .06, .02])
k = np.pi*np.arange(1, 5)
height = b*x + (a/k) @ np.sin(np.outer(k, x))
change = a @ np.cos(np.outer(k, x))
slope = -(a*k) @ np.sin(np.outer(k, x))


def gain(scale):
    h = 1+(b+scale*change)**2
    return 1e6*(np.trapezoid(np.sqrt(h-(scale*slope/A)**2)/h, x)-1/np.hypot(1, b))


fig, (l, r) = plt.subplots(1, 2, figsize=(10., 4.1))
fig.subplots_adjust(left=.07, right=.97, bottom=.17, top=.82, wspace=.35)
for ax, title in zip([l, r], ["A   Cylinder unrolled", "B   Gain over the helix"]):
    ax.set_title(title, loc="left", weight="bold", pad=14, color=ink, fontsize=14)
    ax.spines[["right", "top"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#AAB9C6")
    ax.tick_params(colors=ink, length=0, pad=6)
    ax.grid(axis="y", color="#DEE5EA", lw=.7)
    ax.set_axisbelow(True)
l.plot(x, height, color=teal, lw=2.5, label="Test path")
l.plot(x, b*x, color=ink, ls="--", lw=2, label="Helix")
l.fill_between(x, b*x, height, color=teal, alpha=.07)
l.legend(loc="upper left", frameon=False, labelcolor=ink)
l.set(xlim=(0,1), ylim=(0,.9))
l.set_xlabel("Fraction of wrap", color=ink)
l.set_ylabel("Scaled axial height", color=ink)
s = np.linspace(0., 1.12, 400)
g = np.array([gain(z) for z in s])
r.axhline(0, color=ink, lw=1)
r.plot(s, g, color=ink, lw=1.8)
for positive, color in [(True, teal), (False, red)]:
    r.fill_between(s, g, 0, where=(g>0)==positive, color=color, alpha=.16)
r.plot(1, gain(1), "o", color=teal)
r.annotate("Test path", xy=(1,gain(1)), xytext=(.37, 40),
           arrowprops={"arrowstyle":"->","color":teal}, color=teal, weight="bold")
r.set_xlim(0, 1.12)
r.set_xlabel("Amplitude multiplier", color=ink)
r.set_ylabel(r"$10^6\,[G-G_{\rm helix}]$", color=ink)
fig.savefig(Path(__file__).with_name("winding.png"), dpi=210)
