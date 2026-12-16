"""Plot CFD panels A–C. Keep the summary TSVs beside this script."""

import argparse

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("site_relationships", nargs="?",
                        help="Rule 07 TSV or TSV.gz.")
    parser.add_argument("-o", "--output", default="output.txt", help="Text summary path")
    return parser.parse_args(argv)


def summarize_findings(site_relationships):
    """Count each matched alternative pair, even if a hit has multiple partners.
    DEC 15th Trevor signs this off
    """

    counts = {"delta<0": 0, "delta=0": 0, "delta>0": 0}
    edges = np.linspace(-1, 1, 81) # partition linear space from -1,1 with 0.025 increments (for hist bins)
    histogram = np.zeros(80, dtype=int) # instantiate array of 80 zeros -- we += to this with each iteration
    columns = ["relationship", "is_design_source_ref", "delta_CFD"]

    # Read only three columns in batches to bound memory on whole-genome runs.
    # iterate over chunks of 250k lines
    for df in pd.read_table(site_relationships, usecols=columns, chunksize=250_000):
        syntenic = df["relationship"] == "syntenic_within_tolerance"
        alternative = df["is_design_source_ref"].eq(False)
        delta = df.loc[syntenic & alternative, "delta_CFD"]

        if not delta.between(-1, 1).fillna(False).all():
            # sanity check, domain should be [-1,1], else suspect CFD values miscalced
            raise ValueError("Expected matched alternative delta_CFD values in [-1, 1]")

        counts["delta<0"] += (delta < 0).sum()
        counts["delta=0"] += (delta == 0).sum()
        counts["delta>0"] += (delta > 0).sum()

        # Exact zeros get their own bar.
        histogram += np.histogram(delta[delta != 0], bins=edges)[0] # np.histogram returns tuple of counts, edges

    ## "left": edges[:-1], "right": edges[1:] <- these are the left and right extrema of each bin in the hist
    ## zero hits are separated out to distinguish CFD == 0 and very near but not == zero
    ## whether and how often CFD is very near but not zero is determined by the scoring criteria but this is defensive
    bins = pd.DataFrame({
        "left": edges[:-1],
        "right": edges[1:],
        "nonzero_pairs": histogram,
    })

    # Verify that every observation is accounted for.
    assert histogram.sum() + counts["delta=0"] == sum(counts.values())
    assert histogram[:40].sum() == counts["delta<0"]
    assert histogram[40:].sum() == counts["delta>0"]

    return counts, bins

def write_output(counts, bins, output_path):
    changes = ["lower", "equal", "higher"]
    with open(output_path, "w", encoding="utf-8") as f:
        f.write("Matched alternative pairs")
        for key, value in counts.items():
            f.write(f"{key}: {value}")

def plot_results(thresholds, design, counts, bins):
    blue, green, red, grey = "#24638c", "#047b70", "#c55327", "#496174"
    fig, axes = plt.subplot_mosaic([["A", "B"], ["C", "C"]], figsize=(12, 8.3))
    fig.subplots_adjust(hspace=0.65, wspace=0.28, bottom=0.14)
    for ax in axes.values():
        ax.set_yscale("log")
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dae4e8")
        ax.spines[["left", "top", "right"]].set_visible(False)

    # A. Subtract adjacent cumulative counts to get disjoint intervals.
    a = axes["A"]
    a.set_title("A   CFD across retained hits", loc="left", weight="bold")
    x = np.arange(4)
    for column, genome, offset, color in [
        ("ref_sites", "ISO1", -0.19, blue),
        ("qry_sites", "BL54591", 0.19, green),
    ]:
        totals = thresholds[column].to_numpy()
        hits = -np.diff(totals, append=0)
        a.bar(x + offset, hits, width=0.355, color=color, label=f"{genome} ({totals[0]:,})")
    a.set_xticks(x, ["[0, 0.2)", "[0.2, 0.5)", "[0.5, 0.8)", "[0.8, 1]"])
    a.set(xlabel="CFD score interval", ylabel="Hits (log scale)")
    a.set_ylim(1e5, 1.3e7)
    a.legend(loc="lower left", bbox_to_anchor=(0, 1.12), ncol=2, frameon=False)

    # B. The final row holds exact zeros among guides with a counterpart.
    b = axes["B"]
    total = design["count"].sum()
    unchanged = design["count"].iloc[-1]
    negative = design[design.left < 0]
    large_drop = negative.right <= -0.5
    dropped = negative.loc[large_drop, "count"].sum()
    b.set_title(f"B   CFD at the design locus ({total:,} guides)", loc="left", weight="bold")
    b.bar((negative.left + negative.right) / 2, negative["count"], width=0.023,
          color=np.where(large_drop, red, blue))
    b.bar(0, unchanged, width=0.022, color=green)
    b.set_ylim(1e3, 1.4e7)
    b.axvline(-0.5, ls="--", color=grey)
    b.set(
        xlim=(-1.02, 0.035),
        xlabel="ΔCFD (BL54591 − ISO1)",
        ylabel="Guides (log scale)",
    )

    b.text(
        0, 1.16,
        f"{dropped / total:.2%} fell ≥ 0.5",
        transform=b.transAxes,
        color=red,
    )

    b.text(
        0.55, 1.16,
        f"{unchanged / total:.2%} unchanged",
        transform=b.transAxes,
        color=green,
    )

    # C. Matched alternative site pairs.
    c = axes["C"]

    total = sum(counts.values())
    decreased = counts["delta<0"]
    unchanged = counts["delta=0"]
    increased = counts["delta>0"]

    centers = (bins["left"] + bins["right"]) / 2

    c.set_title(
        f"C   CFD at matched alternative sites ({total:,} pairs)",
        loc="left",
        weight="bold",
    )

    # Plot nonzero changes.
    c.bar(
        centers,
        bins["nonzero_pairs"],
        width=0.021,
        color=np.where(centers < 0, red, green),
    )

    # Plot unchanged pairs independently.
    c.bar(0, unchanged, width=0.009, color=grey)

    c.set(
        xlim=(-1.02, 1.02),
        ylim=(0.5, max(1, max(counts.values())) * 2),
        xlabel="ΔCFD (BL54591 − ISO1)",
        ylabel="Pairs (log scale)",
    )

    c.text(
        0.5, 1.15,
        f"Lower ({decreased:,})      "
        f"Unchanged ({unchanged:,})      "
        f"Higher ({increased:,})",
        transform=c.transAxes,
        ha="center",
    )

    # Export figure.
    for extension in ["pdf", "png", "svg"]:
        fig.savefig(f"CFD_figure.{extension}", dpi=180)

    plt.close(fig)


def main(argv=None) -> int:
    args = parse_args(argv)

    folder = Path(__file__).resolve().parent

    #thresholds = pd.read_table(folder / "threshold_summary.tsv")
    #design = pd.read_table(folder / "delta_bins.tsv")

    counts, bins = summarize_findings(args.site_relationships)

    write_output(counts, bins, args.output)
    plot_results(thresholds, design, counts, bins)

    return 0


if __name__ == "__main__":
    main()