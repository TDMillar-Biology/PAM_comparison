#!/usr/bin/env python3
"""
Characterize ISO1-derived guide targeting across two genome assemblies.

Assign syntenic blocks to genomic alignments, generate candidate
reference-query alignment pairs by protospacerID, and classify
relationships using chromosome, block and projection agreement.

Report findings at three levels:
    1. Individual guides
    2. Individual genomic alignments
    3. Candidate alignment pairs

Alignments without unique syntenic assignments are retained in
alignment-level and guide-level reporting.
"""

from svmu2.orchestration.parse import parse
from svmu2.orchestration.synteny import resolve_synteny
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import gzip

REQUIRED_CFD_COLUMNS = {"protospacerID", "ref_chr", "ref_start", "ref_end"}

def parse_args():
    parser = argparse.ArgumentParser(description="Synteny-guided PAM orthology and conservation statistics")
    parser.add_argument("--ref-cfd", required=True, type=Path)
    parser.add_argument("--query-cfd", required=True, type=Path)
    parser.add_argument("--delta", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--source-manifest", required=True, type=Path, help="PAM discovery TSV; enables alignment/site-level reporting")
    parser.add_argument("--ref-name", default="ISO1")
    parser.add_argument("--query-name", default="BL54591")
    parser.add_argument("--tol", type=int, default=1000,
                        help="Maximum allowable positional deviation from the syntenic projection (bp)")
    args = parser.parse_args()
    if args.tol < 0:
        parser.error("Distance tolerances must be non-negative")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    return args


def load_cfd_table(path: Path) -> pd.DataFrame:
    # Read only once; keep the original columns in matched CSVs for downstream CFD plots.
    df = pd.read_csv(path, dtype={"protospacerID": str, "ref_chr": str,
                                  "ref_start": int, "ref_end": int})
    missing = REQUIRED_CFD_COLUMNS - set(df.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")
    if df["protospacerID"].isna().any():
        raise ValueError(f"{path}: missing protospacerID values")
    df["midpoint"] = (df["ref_start"] + df["ref_end"]) / 2.0
    return df


def assign_synteny(df, trees, mode="reference"):
    # Preserve the existing rule: only unambiguous single-interval assignments
    # are projected. We do not reject pairs solely for differing block IDs.
    df_out = df.copy()
    block_ids, yhats = [], [] # track block_ids and yhats by index
    for row in df.itertuples(index=False):
        tree = trees.get(row.ref_chr) # pull the relevant interval tree
        x = row.midpoint

        if tree is None: # fall back to None
            block_ids.append(None)
            if mode == "reference":
                yhats.append(None)
            continue
        
        hits = tree.at(x)
        if len(hits) == 1:
            hit_data = next(iter(hits)).data
            block_ids.append(hit_data.index)
            if mode == "reference":
                yhats.append((hit_data.slope * x) + hit_data.y_intercept)
        else:
            # No hit or multiple overlapping syntenic intervals: unresolved.
            block_ids.append(None)
            if mode == "reference":
                yhats.append(None)

    df_out["syntenic_block"] = block_ids # add block ids column

    if mode == "reference":
        df_out["yhat"] = yhats # add yhats column

    return df_out


def candidate_counts(ref_df: pd.DataFrame, qry_df: pd.DataFrame) -> dict:
    """Count unique candidate IDs before synteny filtering."""
    ref_ids = pd.Index(ref_df["protospacerID"].unique()) # unique protospacer IDs from ref
    qry_ids = pd.Index(qry_df["protospacerID"].unique()) # unique protospacer IDs from qry
    n_shared = len(ref_ids.intersection(qry_ids, sort=False))
    return {
        "ref_detected": len(ref_ids),
        "qry_detected": len(qry_ids),
        "shared": n_shared,
        "ref_only": len(ref_ids) - n_shared,
        "qry_only": len(qry_ids) - n_shared,
        "total_candidates": len(ref_ids) + len(qry_ids) - n_shared,
    }

def write_paired_relationships(merged, out_dir):
    """Write every candidate pair, including pairs that failed to match."""
    edge_cols = [
        "protospacerID",
        "name_ref", "name_qry",
        "ref_chr_ref", "ref_start_ref", "ref_end_ref",
        "ref_chr_qry", "ref_start_qry", "ref_end_qry",
        "syntenic_block_ref", "syntenic_block_qry",
        "same_chr", "same_block",
        "comparable_proj_dist",
        "relationship",
        "is_design_source_ref",
        "CFD_ref", "CFD_qry", "delta_CFD",
    ]
    
    with gzip.open(out_dir / "all_ref_qry_aln_pairs.tsv.gz", "wt", newline="") as fh:
        first = True
        for start in range(0, len(merged), 200_000):
            # Avoid copying the complete 23M-row join a second time.
            chunk = merged.iloc[start:start + 200_000][edge_cols].copy()
            chunk.to_csv(fh, sep="\t", index=False, header=first, na_rep="NA")
            first = False

def write_all_alns(ref_df, qry_df, source, design_ref_cfd, design_qry_cfd,
                       out_dir, ref_name, qry_name):
    """Write one row per alignment, including unresolved sites."""
    provenance_cols = ["source_chr", "source_start", "source_end", "source_strand", "source_pam"]
    output_cols = ["protospacerID", "name", "assembly", "ref_chr", "ref_start",
                   "ref_end", "protospacer", "genome_target", "wt", "sg", "pam", "CFD",
                   "mismatches", "midpoint", "syntenic_block",
                   "site_class", "site_role", "synteny_status",
                   "has_syntenic_partner", "matches_design_source",
                   "design_source_CFD_ref", "corresponding_source_CFD_query"] + provenance_cols
    target_path = out_dir / "all_alignments_with_provenance.tsv.gz"
    with gzip.open(target_path, "wt", newline="") as fh:
        first = True
        for label, df in ((ref_name, ref_df), (qry_name, qry_df)):
            for start in range(0, len(df), 200_000):
                chunk = df.iloc[start:start + 200_000].copy()
                chunk["assembly"] = label
                chunk["design_source_CFD_ref"] = chunk["protospacerID"].map(design_ref_cfd)
                chunk["corresponding_source_CFD_query"] = chunk["protospacerID"].map(design_qry_cfd)
                for col in provenance_cols:
                    chunk[col] = chunk["protospacerID"].map(source[col])
                # Source and target PAMs are distinct; 'pam' is the dinucleotide
                # fetched from the *aligned genome* and used in CFD scoring.
                chunk.reindex(columns=output_cols).to_csv(
                    fh, sep="\t", index=False, header=first, na_rep="NA"
                )
                first = False

def pair_alignments(ref_df, qry_df, tol):
    """Generate and classify all eligible reference-query alignment pairs."""

    # Exclude alignments with zero or multiple syntenic block assignments.
    ref_mapped = ref_df.dropna(subset=["syntenic_block", "yhat"])
    qry_mapped = qry_df.dropna(subset=["syntenic_block"])

    # Generate the Cartesian product of alignments per guide.
    merged = ref_mapped.merge(
        qry_mapped,
        on="protospacerID",
        how="inner",
        suffixes=("_ref", "_qry"),
    )

    # Determine chromosome and syntenic block agreement.
    merged["same_chr"] = merged["ref_chr_ref"] == merged["ref_chr_qry"]

    merged["same_block"] = (
        merged["same_chr"]
        & (merged["syntenic_block_ref"] == merged["syntenic_block_qry"])
    )

    # Projected distances are undefined between chromosomes.
    merged["comparable_proj_dist"] = (
        (merged["midpoint_qry"] - merged["yhat"])
        .abs()
        .where(merged["same_chr"])
    )

    # Classify each candidate relationship.
    merged["relationship"] = np.select(
        [
            merged["same_block"] & (merged["comparable_proj_dist"] <= tol),
            merged["same_block"] & (merged["comparable_proj_dist"] > tol),
            merged["same_chr"] & ~merged["same_block"],
            ~merged["same_chr"],
        ],
        [
            "syntenic_within_tolerance",
            "same_block_outside_tolerance",
            "same_chr_different_block",
            "different_chr",
        ],
        default="unresolved",
    )

    if merged["relationship"].eq("unresolved").any():
        raise ValueError("Eligible alignment pairs contain unresolved relationships")

    # Negative values indicate reduced predicted cutting activity in the query.
    merged["delta_CFD"] = merged["CFD_qry"] - merged["CFD_ref"]

    return merged

def mark_design_source(ref_df, manifest):
    """
    Identify the original discovery locus for each reference guide.
    Validate manifest consistency and source-assignment cardinality.
    """
    source = manifest.set_index("protospacerID", verify_integrity=True)
    ids = ref_df["protospacerID"]

    # Verify that every observed reference guide exists in the manifest.
    missing = ~ids.isin(source.index)
    if missing.any():
        raise ValueError(
            f"{ids[missing].nunique():,} reference guide IDs missing from manifest"
        )

    # Verify that guide sequences agree with the discovery manifest.
    expected_seq = ids.map(source["guide_23mer"])
    mismatch = ~ref_df["protospacer"].eq(expected_seq).fillna(False)

    if mismatch.any():
        raise ValueError(
            f"{ids[mismatch].nunique():,} guides disagree with manifest sequences"
        )

    # Identify the original discovery locus.
    ref_df["is_design_source"] = (
        ref_df["ref_chr"].eq(ids.map(source["source_chr"]))
        & ref_df["ref_start"].eq(ids.map(source["source_start"]))
        & ref_df["ref_end"].eq(ids.map(source["source_end"]))
        & ref_df["genome_target"].eq(ref_df["protospacer"])
    ).fillna(False)

    # Count design-source assignments per observed reference guide.
    source_counts = ref_df.groupby(
        "protospacerID", sort=False
    )["is_design_source"].sum()

    n_missing = (source_counts == 0).sum()
    n_unique = (source_counts == 1).sum()
    n_multiple = (source_counts > 1).sum()

    print("[INFO] Design-source cardinality (from mark_design_source):")
    print(f"    Reference guides:    {len(source_counts):,}")
    print(f"    No source:           {n_missing:,}")
    print(f"    Unique source:       {n_unique:,}")
    print(f"    Multiple sources:    {n_multiple:,}")

    if n_multiple:
        raise ValueError(
            f"{n_multiple:,} guides have multiple design-source assignments"
        )

    return source

def classify_sites(ref_df, qry_df, merged):
    """Annotate both alignment tables in place and return per-guide source CFD maxima."""
    required = {"protospacerID", "name", "ref_chr", "ref_start", "ref_end",
                "CFD", "pam", "genome_target", "syntenic_block"}
    for side, df in (("reference", ref_df), ("query", qry_df)):
        missing = required - set(df.columns)
        if missing:
            raise ValueError(f"{side} CFD table missing {sorted(missing)}")
        if not df["name"].is_unique:
            raise ValueError(f"{side} alignment names are not unique")

    qualifying = merged["relationship"].eq("syntenic_within_tolerance")
    matching = merged.loc[qualifying, ["name_ref", "name_qry", "is_design_source_ref"]]
    # Names are unique ONLY within their assembly, so never join ref and query
    # by the '_1', '_2', ... suffix. These are independent identifier spaces.
    matched_ref = matching["name_ref"].unique()
    matched_qry = matching["name_qry"].unique()
    source_qry = matching.loc[matching["is_design_source_ref"], "name_qry"].unique()

    ref_df["has_syntenic_partner"] = ref_df["name"].isin(matched_ref)
    qry_df["has_syntenic_partner"] = qry_df["name"].isin(matched_qry)
    qry_df["matches_design_source"] = qry_df["name"].isin(source_qry)
    # In reference rows, source identity and a query source counterpart are
    # different questions. This shared flag means "is the source locus (or
    # its qualified query counterpart)" for each respective assembly.
    ref_df["matches_design_source"] = ref_df["is_design_source"]
    ref_df["site_role"] = np.where(ref_df["is_design_source"],
                                   "design_source", "alternative")
    # Query sites without a source correspondence are not necessarily off-targets:
    # the homologous source may simply be undetectable with our Bowtie settings.
    qry_df["site_role"] = np.where(qry_df["matches_design_source"],
                                   "corresponding_source", "other_target")
    for df in (ref_df, qry_df):
        df["synteny_status"] = np.select(
            [df["has_syntenic_partner"], df["syntenic_block"].isna()],
            ["matched", "unresolved"], default="unmatched"
        )

    # Site classes are independent of the number of Cartesian relationships.
    # A 'query_unmatched' site may be in a changed block, far from a projection,
    # or simply absent from the eligible pair table; it is NOT proof of an
    # evolutionary insertion or proof of no sequence anywhere in ISO1.
    ref_df["site_class"] = np.select(
        [ref_df["is_design_source"], ref_df["syntenic_block"].isna(),
         ref_df["has_syntenic_partner"]],
        ["design_source", "unresolved", "conserved_alternative"],
        default="reference_unmatched",
    )
    qry_df["site_class"] = np.select(
        [qry_df["syntenic_block"].isna(), qry_df["matches_design_source"],
         qry_df["has_syntenic_partner"]],
        ["unresolved", "corresponding_source", "conserved_alternative"],
        default="query_unmatched",
    )

    # Independent per-alignment CFD values (rather than CFD of each pair).
    # The source-site reference score is normally 1.0, but derive it from data.
    design_ref_cfd = (ref_df.loc[ref_df["is_design_source"]]
                      .groupby("protospacerID")["CFD"].max())
    design_qry_cfd = (qry_df.loc[qry_df["matches_design_source"]]
                      .groupby("protospacerID")["CFD"].max())
    return design_ref_cfd, design_qry_cfd

def write_all_guides(ref_df, qry_df, design_ref_cfd, design_qry_cfd, out_dir):
    """Count each alignment once per guide, regardless of its number of partners."""
    tables = []
    for label, df in (("ref", ref_df), ("qry", qry_df)):
        grouped = df.groupby("protospacerID", sort=False)
        table = grouped.size().to_frame(f"n_{label}")
        table[f"n_{label}_matched"] = grouped["has_syntenic_partner"].sum()
        for status in ("unresolved", "unmatched"):
            ids = df.loc[df["synteny_status"].eq(status), "protospacerID"]
            table[f"n_{label}_{status}"] = ids.value_counts(sort=False).reindex(table.index, fill_value=0)
        tables.append(table)

    per_guide = tables[0].join(tables[1], how="outer").fillna(0).astype("int32")
    per_guide["delta_hits"] = per_guide["n_qry"] - per_guide["n_ref"]
    per_guide["design_source_CFD_ref"] = design_ref_cfd
    per_guide["corresponding_source_CFD_query"] = design_qry_cfd
    query_unmatched = qry_df["synteny_status"].eq("unmatched")
    per_guide["max_unmatched_qry_CFD"] = (
        qry_df.loc[query_unmatched].groupby("protospacerID")["CFD"].max()
    )
    per_guide.index.name = "protospacerID"

    for label in ("ref", "qry"):
        cols = [f"n_{label}_{status}" for status in ("matched", "unmatched", "unresolved")]
        if not per_guide[cols].sum(axis=1).eq(per_guide[f"n_{label}"]).all():
            raise AssertionError(f"{label} alignment counts do not reconcile")

    per_guide.to_csv(out_dir / "all_guides.tsv.gz", sep="\t",
                     compression="gzip", na_rep="NA")

def summarize_pairing(ref_df, qry_df, merged, tol):
    """Report alignment assignment and candidate relationship statistics."""

    print("\n[INFO] Syntenic block assignment")

    for label, df in (("Reference", ref_df), ("Query", qry_df)):
        total = len(df)
        assigned = df["syntenic_block"].notna().sum()
        unassigned = total - assigned

        print(f"\n{label} alignments:")
        print(f"    Total:       {total:,}")
        print(f"    Assigned:    {assigned:,} ({100 * assigned / total:.4f}%)")
        print(f"    Unassigned:  {unassigned:,} ({100 * unassigned / total:.4f}%)")

    # Cartesian relationship counts.
    total_pairs = len(merged)
    paired_guides = merged["protospacerID"].nunique()

    print("\n[INFO] Candidate alignment relationships")
    print(f"    Total candidate pairs: {total_pairs:,}")
    print(f"    Unique paired guides:  {paired_guides:,}")

    if not total_pairs:
        return

    # Distribution of relationship classifications.
    relationships = merged["relationship"].value_counts()

    print("\n[INFO] Relationship distribution")

    for relationship, count in relationships.items():
        percent = 100 * count / total_pairs
        print(f"    {relationship}: {count:,} ({percent:.4f}%)")

    # Distribution of projection distances.
    print("\n[INFO] Projected distance distribution (bp)")

    distances = (
        merged.groupby("relationship")["comparable_proj_dist"]
        .describe(percentiles=[0.25, 0.50, 0.75, 0.95, 0.99])
    )

    print(distances.to_string(float_format=lambda x: f"{x:,.3f}"))

    # Sensitivity to the shared-block requirement.
    boundary = (
        merged["relationship"].eq("same_chr_different_block")
        & merged["comparable_proj_dist"].le(tol)
    )

    boundary_pairs = boundary.sum()
    boundary_guides = merged.loc[boundary, "protospacerID"].nunique()

    print(f"\n[INFO] Different-block pairs within {tol:,} bp")
    print(f"    Pairs:  {boundary_pairs:,}")
    print(f"    Guides: {boundary_guides:,}")

def summarize_correspondence(ref_df, merged):
    """Report correspondence multiplicity among qualifying relationships."""

    qualifying = merged.loc[
        merged["relationship"].eq("syntenic_within_tolerance"),
        [
            "protospacerID", "name_ref", "name_qry",
            "is_design_source_ref", "CFD_qry",
        ],
    ]

    # Number of qualifying partners per alignment.
    ref_degree = qualifying.groupby("name_ref", sort=False).size()
    qry_degree = qualifying.groupby("name_qry", sort=False).size()

    print("\n[INFO] Reference alignment partner multiplicity")
    print(ref_degree.value_counts().sort_index().to_string())

    print("\n[INFO] Query alignment partner multiplicity")
    print(qry_degree.value_counts().sort_index().to_string())

    # Reciprocal one-to-one relationships.
    unique_ref = qualifying["name_ref"].map(ref_degree).eq(1)
    unique_qry = qualifying["name_qry"].map(qry_degree).eq(1)

    print("\n[INFO] Qualifying relationship multiplicity")
    print(f"    Total:        {len(qualifying):,}")
    print(f"    One-to-one:   {(unique_ref & unique_qry).sum():,}")
    print(f"    One-to-many:  {(~unique_ref & unique_qry).sum():,}")
    print(f"    Many-to-one:  {(unique_ref & ~unique_qry).sum():,}")
    print(f"    Many-to-many: {(~unique_ref & ~unique_qry).sum():,}")

    # Corresponding query alignments per reference design source.
    sources = ref_df.loc[
        ref_df["is_design_source"], "protospacerID"
    ]

    source_pairs = qualifying.loc[
        qualifying["is_design_source_ref"]
    ]

    source_counts = (
        source_pairs.groupby("protospacerID", sort=False)["name_qry"]
        .nunique()
        .reindex(sources, fill_value=0)
    )

    print("n[INFO] Design-source correspondence")
    print(f"    Total sources:          {len(sources):,}")
    print(f"    No counterpart:         {source_counts.eq(0).sum():,}")
    print(f"    Unique counterpart:     {source_counts.eq(1).sum():,}")
    print(f"    Multiple counterparts:  {source_counts.gt(1).sum():,}")

    # CFD disagreement among multiple counterparts.
    scores = (
        source_pairs.groupby("protospacerID", sort=False)["CFD_qry"]
        .agg(["min", "max"])
    )

    spread = scores["max"] - scores["min"]

    print("\n[INFO] Corresponding-source CFD variation")
    print(f"    Different CFD values: {spread.gt(0).sum():,}")
    print(f"    CFD range >= 0.1:     {spread.ge(0.1).sum():,}")
    print(f"    CFD range >= 0.5:     {spread.ge(0.5).sum():,}")

    # Query alignments matching both reference roles.
    mixed_roles = (
        qualifying.groupby("name_qry", sort=False)["is_design_source_ref"]
        .nunique()
        .gt(1)
    )

    print("\n[INFO] Query alignments matching both reference roles")
    print(f"    Mixed-role alignments: {mixed_roles.sum():,}")

def main():
    args = parse_args()
    ref_cfd = load_cfd_table(args.ref_cfd)
    qry_cfd = load_cfd_table(args.query_cfd) # good

    counts = candidate_counts(ref_cfd, qry_cfd) # reporting only
    print(f"[INFO] Unique candidate IDs: {counts['ref_detected']:,} ref; "
          f"{counts['qry_detected']:,} query; {counts['shared']:,} shared")

    _, primary_alns = parse(args.delta) # from svmu
    resolve_synteny(primary_alignments=primary_alns, breakpoint_map=None)
    ref_trees = {aln.reference: aln.reference_synteny_tree for aln in primary_alns.values()}
    qry_trees = {aln.query: aln.query_synteny_tree for aln in primary_alns.values()}

    ref_df = assign_synteny(ref_cfd, ref_trees, mode="reference") # tracks a unique name and protospacerID
    qry_df = assign_synteny(qry_cfd, qry_trees, mode="query")

    # track guides which could not be assigned to a syntenic block (num hits != 1)
    unassigned_ref = ref_df[ref_df["syntenic_block"].isna()]
    unassigned_qry = qry_df[qry_df["syntenic_block"].isna()]
    unassigned_ref.to_csv(args.out_dir / "unassigned_ref.csv", index=False)
    unassigned_qry.to_csv(args.out_dir / "unassigned_qry.csv", index=False)

    print(f"[INFO] Alignment rows without unique synteny: "
          f"{len(unassigned_ref):,} reference; {len(unassigned_qry):,} query")

    manifest = pd.read_csv(args.source_manifest, sep="\t") # load provenance
    # manifest schema comes from pam_discovery
    # fields = ["protospacerID", "source_chr", "source_start", "source_end", "source_strand", "guide_23mer", "guide_20mer", "source_pam"]
    source = mark_design_source(ref_df, manifest)
    # Give both DataFrames a same-named flag so merge() produces the
    # explicit _ref/_qry suffixes used by the relationship report.
    qry_df["is_design_source"] = False

    merged = pair_alignments(ref_df, qry_df, args.tol)

    summarize_pairing(ref_df, qry_df, merged, args.tol) # write summary statistics for the cartesian product and synteny findings
    summarize_correspondence(ref_df, merged)
    # Classify individual alignments and calculate source CFD scores.
    design_ref_cfd, design_qry_cfd = classify_sites(
        ref_df, qry_df, merged
    )

    ## There are three tiers of outputs. Single guide findings, single alignment findings, paired findings
    # One row per guide.
    write_all_guides(
        ref_df, qry_df,
        design_ref_cfd, design_qry_cfd,
        args.out_dir
    )

    # One row per alignment.
    write_all_alns(
        ref_df, qry_df, source,
        design_ref_cfd, design_qry_cfd,
        args.out_dir, args.ref_name, args.query_name
    )

    # One row per candidate alignment pair.
    write_paired_relationships(merged, args.out_dir)
    
if __name__ == "__main__":
    main()
