#!/usr/bin/env bash
# Run from the PAM repository root. Pass --dry-run to preview.
set -euo pipefail

dry_run=false
case "${1-}" in
    --dry-run) dry_run=true; shift ;;
esac
if (( $# )) || [[ ! -f workflow/Snakefile || ! -f config/config.yaml || ! -f .gitignore ]]; then
    echo 'Run from the PAM repository root: bash prune_pam.sh [--dry-run]' >&2
    exit 1
fi

# Only these files move. Remove a line to keep that file in place.
files=(
    '.~lock.PAM_246305.csv#'
    'PAM_snakemake_dec4'
    'cartesian_relationship_distribution.tsv'
    'debug_duplicates.csv'
    'duplicates.csv'
    'filegraph.png'
    'filegraph.svg'
    'gene_proximity_dag.svg'
    'information.tsv'
    'orthology_audit/cfd_summary_after.txt'
    'orthology_audit/cfd_summary_before.txt'
    'orthology_audit/sunburst_after.png'
    'orthology_audit/sunburst_before.png'
    'resolve_conda_envs.sh'
    'rulegraph.png'
    'run_pam_analysis.sh'
    'short_circuit_bowtie.slurm'
    'small_duplicates.csv'
    'subsample.sh'
    'subset_debugging.csv'
    'test/ISO1_BL54591.delta'
    'test/qry_cfd.csv'
    'test/ref_cfd.csv'
    'test/run_test.sh'
    'test/summary.csv'
    'workflow/__pycache__/Snakefilecpython-310.pyc'
    'workflow/containers/defs/PAM_orthology.def'
    'workflow/envs/PAM_orthology.yaml'
    'workflow/envs/alignment.yaml'
    'workflow/envs/liftoff.yaml'
    'workflow/envs/mapping.yaml'
    'workflow/envs/masking.yaml'
    'workflow/envs/python_bio.yaml'
    'workflow/envs/scaffolding.yaml'
    'workflow/envs/utilities.yaml'
    'workflow/rules/old/mapping.smk'
    'workflow/rules/old/preliminaries.smk'
    'workflow/rules/old/scoring.smk'
    'workflow/rules/old/tmp.smk'
    'workflow/scripts/PAM_orthology_candidate.py'
    'workflow/scripts/annotate_synteny.py'
    'workflow/scripts/audit_multiplicity_suppression.py'
    'workflow/scripts/classify_pam_orthology.py'
    'workflow/scripts/classify_pam_orthology_svmu_adapted.py'
    'workflow/scripts/compute_CFD_batch.py'
    'workflow/scripts/export_gene_for_mega.py'
    'workflow/scripts/freestyle_PAM_orthology.py'
    'workflow/scripts/mean_cfd_by_mismatches.py'
    'workflow/scripts/merge_synteny_corrected.py'
    'workflow/scripts/plot_mapping_distribution.py'
    'workflow/scripts/plot_multiplicity.py'
    'workflow/scripts/project_candidate_guides.py'
    'workflow/scripts/synteny_mapper_old.py'
)

# Check all destinations before changing anything.
pending=()
for src in "${files[@]}"; do
    if [[ ! -e "$src" && ! -L "$src" ]]; then
        printf 'Skip missing source: %s\n' "$src"
        continue
    fi
    if [[ ! -f "$src" || -L "$src" || -e "hold/$src" || -L "hold/$src" ]]; then
        printf 'Stopped: unexpected source or existing destination for %s\n' "$src" >&2
        exit 1
    fi
    parent="hold/$src"
    while [[ "$parent" == */* ]]; do
        parent=${parent%/*}
        if [[ -L "$parent" || ( -e "$parent" && ! -d "$parent" ) ]]; then
            printf 'Stopped: invalid destination directory %s\n' "$parent" >&2
            exit 1
        fi
    done
    pending+=("$src")
done

printf 'mkdir -p hold\n'
if ! "$dry_run"; then mkdir -p hold; fi

if ! grep -Fxq '/hold/' .gitignore; then
    printf 'Append /hold/ to .gitignore\n'
    if ! "$dry_run"; then printf '\n/hold/\n' >> .gitignore; fi
fi

for src in "${pending[@]}"; do
    dest="hold/$src"
    dir=${dest%/*}
    printf 'mkdir -p -- %q\nmv -nT -- %q %q\n' "$dir" "$src" "$dest"
    if ! "$dry_run"; then
        mkdir -p -- "$dir"
        mv -nT -- "$src" "$dest"
        [[ ! -e "$src" ]] || { echo "Move failed: $src" >&2; exit 1; }
    fi
done
printf 'Files selected: %d of %d\n' "${#pending[@]}" "${#files[@]}"
