"""Usage: python3 plot_multiplicity.py guide_targeting_summary.tsv.gz"""
import sys

import matplotlib.pyplot as plt
import pandas as pd

# Each row represents one ISO1 design source, including guides with no BL54591 hits.
df = pd.read_csv(sys.argv[1], sep="\t", usecols=["n_ref", "n_qry"])
n = len(df)
delta = df["n_qry"] - df["n_ref"]

blue, teal, orange, grey = "#26658b", "#007b74", "#c15426", "#586d7b"
fig, axes = plt.subplot_mosaic([["A", "B"], ["C", "C"]], figsize=(11, 8))
fig.subplots_adjust(hspace=0.78, wspace=0.25, left=0.09, right=0.97, top=0.89)

# A and B. How many times does each guide map in each assembly?
def plot_assembly(ax, title, hits, color):
    counts = hits.value_counts().sort_index()
    ax.bar(counts.index, counts, color=color, width=0.7)
    ax.set_title(title, loc="left", weight="bold", pad=34)
    ax.set_title(f"Mean  {hits.mean():.3f} hits / guide", loc="right", color=color, pad=34)
    ax.text(0, 1.07, f"{hits.sum():,} alignments across {n:,} guides", transform=ax.transAxes)
    ax.set_xlabel("Retained alignments per guide")
    for k in (0, 1):
        if k in counts:
            ax.text(k, counts[k] * 1.2, f"{counts[k]/n:.2%}", ha="center", weight="bold")

plot_assembly(axes["A"], "A   ISO1", df["n_ref"], blue)
plot_assembly(axes["B"], "B   BL54591", df["n_qry"], teal)

# Use identical axes so the two distributions are directly comparable.
axes["A"].sharex(axes["B"])
axes["A"].sharey(axes["B"])
axes["A"].set_xticks(range(df.max().max() + 1))

# C. How much did the hit count change for each individual guide?
ax = axes["C"]
counts = delta.value_counts().sort_index()
colors = [orange if x < 0 else teal if x > 0 else grey for x in counts.index]
ax.bar(counts.index, counts, color=colors, width=0.7)
ax.set_xticks(range(delta.min(), delta.max() + 1))
ax.set_xlabel("Difference in hits per guide  (BL54591 − ISO1)")
ax.set_title("C   Paired change in mapping multiplicity", loc="left", weight="bold", pad=34)
changed = (delta != 0).sum()
ax.set_title(f"{changed:,} guides changed ({changed/n:.2%})", loc="right", pad=34)

for x, label, count, color in [
    (0.15, "Fewer hits", (delta < 0).sum(), orange),
    (0.50, "Equal counts", (delta == 0).sum(), grey),
    (0.85, "More hits", (delta > 0).sum(), teal),
]:
    ax.text(x, 1.07, f"{label}   {count:,} ({count/n:.2%})",
            transform=ax.transAxes, ha="center", color=color, weight="bold")

for ax in axes.values():
    ax.set_yscale("log")
    ax.margins(x=0.02, y=0.13)
    ax.set_ylabel("Guides (log scale)")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dbe4e8")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(which="both", length=0, pad=6)

fig.text(0.09, 0.02, "All retained alignments are included, even at CFD = 0. Equal counts can represent different genomic locations.", color=grey)
fig.savefig("mapping_multiplicity.pdf")
fig.savefig("mapping_multiplicity.png", dpi=300)
