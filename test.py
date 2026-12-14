import csv
from collections import Counter

directory = "results/08_cfd_sensitivity/ISO1_release6_BL54591"

input_file = f"{directory}/candidate_gene_portability.tsv"
output_file = f"{directory}/high_priority_gene_candidates.tsv"

candidates = []

with open(input_file) as handle:
    reader = csv.DictReader(handle, delimiter="\t")

    for row in reader:
        if row["audit_class"] != "UNMATCHED_DESIGN_SOURCE_NEAR_GENE":
            continue

        if row["source_status"] != "unmatched":
            continue

        if float(row["source_CFD"]) != 1.0:
            continue

        if int(row["n_qry_0.8"]) != 0:
            continue

        candidates.append(row)

candidates.sort(
    key=lambda row: (
        row["gene"],
        int(row["n_ref_all"]) != 1,
        int(row["n_qry_all"]),
        row["protospacer_id"]
    )
)

with open(output_file, "w", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=reader.fieldnames,
        delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(candidates)

print("High-priority candidates:", len(candidates))

for gene, count in sorted(Counter(r["gene"] for r in candidates).items()):
    print(f"{gene}: {count}")

print("\nCandidates with exactly one ISO1 alignment:")
for gene, count in sorted(
    Counter(
        r["gene"] for r in candidates
        if int(r["n_ref_all"]) == 1
    ).items()
):
    print(f"{gene}: {count}")
