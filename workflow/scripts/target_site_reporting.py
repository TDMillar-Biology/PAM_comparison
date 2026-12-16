"""Classify alignments and report sites, candidate pairs and guides."""

import gzip

import numpy as np


def mark_design_source(ref_df, manifest):
    """Flag the original ISO1 alignment using full-chromosome coordinates."""
    source = manifest.set_index("protospacerID", verify_integrity=True)
    ref_df["is_design_source"] = (
        ref_df["ref_chr"].eq(ref_df["protospacerID"].map(source["source_chr"]))
        & ref_df["ref_start"].eq(ref_df["protospacerID"].map(source["source_start"]))
        & ref_df["ref_end"].eq(ref_df["protospacerID"].map(source["source_end"]))
        & ref_df["genome_target"].eq(ref_df["protospacer"])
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


def write_target_sites(ref_df, qry_df, source, design_ref_cfd, design_qry_cfd,
                       out_dir, ref_name, qry_name):
    """Write one row per alignment, including unresolved sites."""
    provenance_cols = ["source_chr", "source_start", "source_end", "source_strand", "source_pam"]
    output_cols = ["protospacerID", "name", "assembly", "ref_chr", "ref_start",
                   "ref_end", "protospacer", "genome_target", "wt", "sg", "pam", "CFD",
                   "mismatches", "midpoint", "syntenic_block",
                   "site_class", "site_role", "synteny_status",
                   "has_syntenic_partner", "matches_design_source",
                   "design_source_CFD_ref", "corresponding_source_CFD_query"] + provenance_cols
    target_path = out_dir / "target_sites.tsv.gz"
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


def write_site_relationships(merged, out_dir):
    """Write every candidate pair, including pairs that failed to match."""
    edge_cols = ["protospacerID", "name_ref", "name_qry", "ref_chr_ref",
                 "ref_start_ref", "ref_end_ref", "ref_chr_qry", "ref_start_qry",
                 "ref_end_qry", "syntenic_block_ref", "syntenic_block_qry",
                 "same_chr", "same_block", "comparable_proj_dist", "relationship",
                 "is_design_source_ref", "CFD_ref", "CFD_qry"]
    with gzip.open(out_dir / "site_relationships.tsv.gz", "wt", newline="") as fh:
        first = True
        for start in range(0, len(merged), 200_000):
            # Avoid copying the complete 23M-row join a second time.
            chunk = merged.iloc[start:start + 200_000][edge_cols].copy()
            chunk["delta_CFD"] = chunk["CFD_qry"] - chunk["CFD_ref"]
            chunk.to_csv(fh, sep="\t", index=False, header=first, na_rep="NA")
            first = False


def write_guide_targeting_summary(ref_df, qry_df, design_ref_cfd, design_qry_cfd, out_dir):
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

    per_guide.to_csv(out_dir / "guide_targeting_summary.tsv.gz", sep="\t",
                     compression="gzip", na_rep="NA")


def write_analysis_tables(ref_df, qry_df, merged, source, out_dir, ref_name, qry_name):
    """Run the four reporting steps for the synteny mapper."""
    ref_cfd, qry_cfd = classify_sites(ref_df, qry_df, merged)
    write_target_sites(ref_df, qry_df, source, ref_cfd, qry_cfd, out_dir, ref_name, qry_name)
    write_site_relationships(merged, out_dir)
    write_guide_targeting_summary(ref_df, qry_df, ref_cfd, qry_cfd, out_dir)
