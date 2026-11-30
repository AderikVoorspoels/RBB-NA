"""Draw the strand / pair / step numbering figure of the user guide.

    python3 strands.py      # writes strands.pdf (for the PDF guide) and strands.png (for GitHub)
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

seq1 = "CGCGAATTCGCG"                       # strand I, residues 1-12, 5'->3'
comp = {"A": "T", "T": "A", "G": "C", "C": "G"}
n = len(seq1)

fig, ax = plt.subplots(figsize=(10, 3.3))
ax.set_xlim(-1.6, n + 0.2)
ax.set_ylim(-1.9, 2.0)
ax.axis("off")

ytop, ybot = 1.0, -0.2
ax.plot([-0.4, n - 0.6], [ytop + 0.45] * 2, color="0.2", lw=3, solid_capstyle="round")
ax.plot([-0.4, n - 0.6], [ybot - 0.45] * 2, color="0.2", lw=3, solid_capstyle="round")
ax.annotate("", xy=(n - 0.3, ytop + 0.45), xytext=(n - 0.75, ytop + 0.45),
            arrowprops=dict(arrowstyle="-|>", color="0.2", lw=2))
ax.annotate("", xy=(-0.7, ybot - 0.45), xytext=(-0.25, ybot - 0.45),
            arrowprops=dict(arrowstyle="-|>", color="0.2", lw=2))
ax.text(-1.5, ytop + 0.45, "strand I\n5'", ha="left", va="center", fontsize=10)
ax.text(n + 0.15, ytop + 0.45, "3'", ha="left", va="center", fontsize=10)
ax.text(-1.5, ybot - 0.45, "strand II\n3'", ha="left", va="center", fontsize=10)
ax.text(n + 0.15, ybot - 0.45, "5'", ha="left", va="center", fontsize=10)

for j in range(n):
    r1, r2 = j + 1, 2 * n - j                 # residue numbers: 1..12 and 24..13
    ax.plot([j, j], [ytop + 0.45, ytop + 0.15], color="0.2", lw=2)
    ax.plot([j, j], [ybot - 0.45, ybot - 0.15], color="0.2", lw=2)
    ax.text(j, ytop - 0.05, f"{seq1[j]}{r1}", ha="center", va="center", fontsize=11)
    ax.text(j, ybot + 0.05, f"{comp[seq1[j]]}{r2}", ha="center", va="center", fontsize=11)
    ax.plot([j, j], [ytop - 0.25, ybot + 0.25], color="0.75", lw=1, ls=":")
    ax.text(j, -1.15, f"{j}", ha="center", va="center", fontsize=10, color="tab:blue")
    if j < n - 1:
        ax.text(j + 0.5, -1.55, f"{j}", ha="center", va="center", fontsize=10, color="tab:red")

ax.text(-1.5, -1.15, "pair index", ha="left", va="center", fontsize=10, color="tab:blue")
ax.text(-1.5, -1.55, "step index", ha="left", va="center", fontsize=10, color="tab:red")
ax.text((n - 1) / 2, 1.85, "STRAND1=1-12 STRAND2=13-24      (both strands 5'→3')",
        ha="center", va="center", fontsize=11, family="monospace")

fig.tight_layout()
fig.savefig("strands.pdf")
fig.savefig("strands.png", dpi=200)
