
#!/usr/bin/env python3
import argparse
import csv
import gzip
from pathlib import Path
from Bio import SeqIO

parser = argparse.ArgumentParser()
parser.add_argument("--candidates", required=True)
parser.add_argument("--discovery-fasta", required=True)
parser.add_argument("--outdir", required=True)
args = parser.parse_args()

out = Path(args.outdir)
out.mkdir(parents=True, exist_ok=True)

# Read candidate metadata.
with open(args.candidates) as f:
    rows = [
        r for r in csv.DictReader(f, delimiter="\t")
        if r["gene"] == "Ubx"
        and int(r["n_ref_all"]) == 1
    ]

ids = {r["protospacer_id"] for r in rows}
assert len(ids) == 30, f"Expected 30 unique Ubx guides, got {len(ids)}"

# BED intervals use the source coordinates, 0-based half-open.
with open(out / "Ubx_30_guides.bed", "w") as f:
    for r in sorted(rows, key=lambda x: int(x["source_start"])):
        f.write(
            f'{r["source_chr"]}\t{r["source_start"]}\t'
            f'{r["source_end"]}\t{r["protospacer_id"]}\t0\t.\n'
        )

# Preserve the original FASTA records.
opener = gzip.open if args.discovery_fasta.endswith(".gz") else open
found = {}

with opener(args.discovery_fasta, "rt") as f:
    for record in SeqIO.parse(f, "fasta"):
        if record.id in ids:
            if record.id in found:
                raise ValueError(f"Duplicate guide ID: {record.id}")
            found[record.id] = record

missing = ids - found.keys()
if missing:
    raise ValueError(
        f"Missing {len(missing)} guide records: {sorted(missing)}"
    )

# Write records ordered by genomic position.
ordered = [
    found[r["protospacer_id"]]
    for r in sorted(rows, key=lambda x: int(x["source_start"]))
]

SeqIO.write(ordered, out / "Ubx_30_guides.fasta", "fasta")

with open(out / "Ubx_30_metadata.tsv", "w", newline="") as f:
    writer = csv.DictWriter(
        f, fieldnames=list(rows[0]), delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(
        sorted(rows, key=lambda x: int(x["source_start"]))
    )

print(f"Extracted {len(ordered)} original discovery records")
print(f"Output directory: {out}")
