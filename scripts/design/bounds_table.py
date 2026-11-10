# Render the design-variable bounds of the chamber parametrization as a white-background PNG table.
# Usage: python3 scripts/design/bounds_table.py out/tables/bounds.png
import sys, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rows = [
    ("upper wall y",            "0.20 (lead half-width 0.15 + 0.05)", "0.95 (box top minus 2 cells)"),
    ("lower wall y",            "-0.95",                              "-0.20"),
    ("wall x",                  "1.0 minus overhang",                 "3.0 plus overhang (now 0)"),
    ("obstacle center x",       "1.3",                                "2.7"),
    ("obstacle center y",       "-0.42",                              "0.42"),
    ("obstacle base radius R0", "0.08",                               "0.50"),
    ("harmonic n amplitude",    "-0.12 / n",                          "0.12 / n"),
    ("obstacle to wall clearance", "0.10 (penalty)",   "none"),
]
cols = ["quantity", "lower bound", "upper bound"]

fig, ax = plt.subplots(figsize=(11, 0.42 * (len(rows) + 1) + 0.5))
fig.patch.set_facecolor("white"); ax.set_facecolor("white"); ax.axis("off")
tbl = ax.table(cellText=rows, colLabels=cols, loc="center", cellLoc="left", colLoc="left",
               colWidths=[0.30, 0.38, 0.32])
tbl.auto_set_font_size(False); tbl.set_fontsize(11); tbl.scale(1, 1.5)
for (r, c), cell in tbl.get_celld().items():
    cell.set_edgecolor("#999999"); cell.set_facecolor("white")
    cell.get_text().set_color("black")
    if r == 0:
        cell.get_text().set_fontweight("bold"); cell.set_facecolor("#f0f0f0")
ax.set_title("Design variable bounds (lead width W = 0.30, box 4 x 2, chamber x in [1, 3])",
             fontsize=12, pad=2, color="black", y=0.93)
fig.savefig(sys.argv[1], dpi=200, bbox_inches="tight", facecolor="white")
print("wrote", sys.argv[1])
