# Three transport regimes of electrons in a clean 2D channel: ballistic, hydrodynamic, Ohmic.
# Usage: python3 scripts/design/regimes_figure.py out.png
import sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rng = np.random.default_rng(4)
BLUE, WALL, RED = "#1f6fb5", "#9a9a9a", "#c0392b"
fig, axes = plt.subplots(1, 3, figsize=(13, 4.3), facecolor="white")

def channel(ax, title, sub, scale):
    ax.set_xlim(0, 4); ax.set_ylim(-1.15, 1.75); ax.set_aspect("equal"); ax.axis("off")
    for y0 in (0.6, -0.78):
        ax.add_patch(plt.Rectangle((0, y0), 4, 0.18, color=WALL, lw=0))
    ax.text(2, 1.52, title, ha="center", va="center", fontsize=17, fontweight="bold")
    ax.text(2, 1.12, sub, ha="center", va="center", fontsize=11.5, color="#333333")
    ax.text(2, -1.02, scale, ha="center", va="center", fontsize=11.5, color="#333333")

def path(ax, xs, ys, arrow=True):
    ax.plot(xs, ys, color=BLUE, lw=1.8, solid_capstyle="round", zorder=3)
    ax.plot(xs[0], ys[0], "o", color=BLUE, ms=6, zorder=4)
    if arrow:
        ax.annotate("", xy=(xs[-1], ys[-1]), xytext=(xs[-2], ys[-2]),
                    arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.8, mutation_scale=14), zorder=4)

# ballistic: straight flights, bouncing only off the walls
ax = axes[0]
channel(ax, "Ballistic", "straight paths, collisions only with the walls", "mean free path  >  channel width")
for y0, slope, xend in ((-0.35, 0.95, 3.85), (0.35, -0.42, 3.55)):
    xs, ys, x, y, sl = [0.15], [y0], 0.15, y0, slope
    while x < xend:
        wall = 0.6 if sl > 0 else -0.6
        dx = (wall - y) / sl
        if x + dx > xend:
            y += sl * (xend - x); x = xend
        else:
            x += dx; y = wall; sl = -sl
        xs.append(x); ys.append(y)
    path(ax, xs, ys)

# hydrodynamic: collective flow, fastest in the middle (Poiseuille profile)
ax = axes[1]
channel(ax, "Hydrodynamic", "electrons collide with each other and flow like a fluid", "electron-electron collisions dominate")
for y in np.linspace(-0.45, 0.45, 7):
    v = 1 - (y / 0.6) ** 2
    ax.annotate("", xy=(0.35 + 1.25 * v, y), xytext=(0.35, y),
                arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.8, mutation_scale=13), zorder=4)
    ax.annotate("", xy=(2.25 + 1.25 * v, y), xytext=(2.25, y),
                arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.8, mutation_scale=13), zorder=4)
yy = np.linspace(-0.6, 0.6, 60)
for x0 in (0.35, 2.25):
    ax.plot(x0 + 1.25 * (1 - (yy / 0.6) ** 2), yy, color=BLUE, lw=1.0, ls="--", alpha=0.7, zorder=2)

# Ohmic: random scattering off impurities and vibrations, slow net drift
ax = axes[2]
channel(ax, "Ohmic", "scattering off impurities and lattice vibrations", "mean free path  <  channel width  (red: scattering sites)")
for y0 in (0.1,):
    xs, ys = [0.15], [y0]
    while xs[-1] < 3.6:
        ang = rng.uniform(-1.5, 1.5)
        ynew = ys[-1] + 0.36 * np.sin(ang)
        if abs(ynew) > 0.5: ynew = ys[-1] - 0.36 * np.sin(ang)
        xs.append(xs[-1] + 0.36 * abs(np.cos(ang)) * 0.6 + 0.06); ys.append(ynew)
    path(ax, xs, ys)
    ax.plot(xs[1:-1], ys[1:-1], "x", color=RED, ms=8, mew=2, zorder=5)
ax.plot(rng.uniform(0.3, 3.7, 10), rng.uniform(-0.5, 0.5, 10), "x", color=RED, ms=8, mew=2, zorder=2)

fig.subplots_adjust(left=0.01, right=0.99, top=0.98, bottom=0.02, wspace=0.05)
fig.savefig(sys.argv[1], dpi=200, facecolor="white", bbox_inches="tight", pad_inches=0.15)
