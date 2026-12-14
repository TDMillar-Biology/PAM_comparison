#!/usr/bin/env python3
"""Exclude guides suppressed in exactly one genome from both CFD CSVs."""
import argparse
import csv
from pathlib import Path


def filter_csv(source, destination, excluded):
    destination.parent.mkdir(parents=True, exist_ok=True)
    kept = removed = 0
    with source.open(newline='', encoding='utf-8') as src, destination.open('w', newline='', encoding='utf-8') as dst:
        reader = csv.DictReader(src)
        if not reader.fieldnames or 'protospacerID' not in reader.fieldnames:
            raise ValueError(f'{source}: expected protospacerID column')
        writer = csv.DictWriter(dst, fieldnames=reader.fieldnames)
        writer.writeheader()
        for record in reader:
            if record['protospacerID'] in excluded:
                removed += 1
            else:
                writer.writerow(record)
                kept += 1
    return kept, removed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ref', required=True, type=Path)
    parser.add_argument('--qry', required=True, type=Path)
    parser.add_argument('--differential', required=True, type=Path)
    parser.add_argument('--ref-out', required=True, type=Path)
    parser.add_argument('--qry-out', required=True, type=Path)
    args = parser.parse_args()

    excluded = {line.strip() for line in args.differential.read_text().splitlines() if line.strip()}
    if not excluded:
        raise ValueError('Differentially suppressed guide ID list is empty; refusing to filter')
    if args.ref.resolve() == args.ref_out.resolve() or args.qry.resolve() == args.qry_out.resolve():
        raise ValueError('Filtered output paths must not overwrite raw CFD inputs')

    print(f'Differentially suppressed guide IDs: {len(excluded):,}')
    for name, source, destination in [
        ('ISO1', args.ref, args.ref_out),
        ('BL54591', args.qry, args.qry_out),
    ]:
        kept, removed = filter_csv(source, destination, excluded)
        print(f'{name}: retained {kept:,} alignment rows; removed {removed:,} alignment rows')


if __name__ == '__main__':
    main()
