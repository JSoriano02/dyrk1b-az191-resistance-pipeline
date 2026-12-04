#!/usr/bin/env python3
import pandas as pd
import argparse
import re

# DYRK1B kinase domain boundaries resolved in the reference crystal structure
KINASE_DOMAIN_START = 78
KINASE_DOMAIN_END = 442


def extract_position(change_str) -> int:
    """
    Extracts the residue number from a GDC 'protein_change' value.

    GDC writes these as two whitespace-separated fields, e.g. "DYRK1B E112K",
    so the residue number is the first run of digits in the second field.
    Returns -1 when no position can be read, which excludes the row downstream.
    """
    parts = str(change_str).split()
    if len(parts) > 1:
        match = re.search(r'\d+', parts[1])
        return int(match.group()) if match else -1
    return -1


def extract_substitution(change_str) -> str:
    """
    Extracts the bare substitution from a GDC 'protein_change' value.

    "DYRK1B E112K" -> "E112K". Tolerates a "p." prefix, which the API carries
    and the portal export does not. Returns "" when nothing matches.

    Reads the second field only, never the whole string: the gene symbol itself
    ends in "K1B", which a letter-digit-letter search would happily return as a
    substitution.
    """
    parts = str(change_str).split()
    if len(parts) < 2:
        return ""
    match = re.search(r'([A-Z])(\d+)([A-Z])', parts[1])
    return match.group(0) if match else ""


def select_requested(df_domain, requested):
    """
    Picks the named substitutions, in the order they were asked for.

    Raises ValueError when one is absent, rather than quietly analysing fewer
    mutations than were asked for: a missing name means the pinned set and the
    mutation table disagree, which is exactly what should stop a run.
    """
    df = df_domain.copy()
    df['Substitution'] = df['protein_change'].apply(extract_substitution)

    missing = [name for name in requested if name not in set(df['Substitution'])]
    if missing:
        raise ValueError(
            "Not in the mutation table, or outside the kinase domain: "
            + ", ".join(missing)
        )

    order = {name: i for i, name in enumerate(requested)}
    picked = df[df['Substitution'].isin(order)].drop_duplicates('Substitution')
    return picked.sort_values(by='Substitution', key=lambda col: col.map(order))


def filter_gdc_mutations(input_tsv, output_csv, top_n=3, requested=None):
    # 1. Load the raw GDC TSV file
    df = pd.read_csv(input_tsv, sep='\t')
    
    # 2. Filter strictly for 'Missense' mutations using the exact GDC column name
    df_missense = df[df['consequence'].str.contains('Missense', case=False, na=False)].copy()
    
    # 3. Extract the amino acid position from the 'protein_change' column
    df_missense['AA_Position'] = df_missense['protein_change'].apply(extract_position)
    
    # 4. Filter by the DYRK1B kinase domain boundaries (residues 78 to 442)
    df_domain = df_missense[(df_missense['AA_Position'] >= KINASE_DOMAIN_START) &
                            (df_missense['AA_Position'] <= KINASE_DOMAIN_END)].copy()
    
    # 5. Extract the number of affected patients using the exact GDC column name
    df_domain['Patient_Count'] = df_domain['num_ssm_affected_cases'].fillna(0).astype(int)
    
    # 6. Select the mutations to analyse
    if requested:
        # An explicit set was asked for. Frequency does not rank these: apart
        # from E112K, the GDC table carries a long tie at two affected cases,
        # so "the top three" would be decided by the row order of whichever
        # export is on disk.
        df_final = select_requested(df_domain, requested)
    else:
        df_sorted = df_domain.sort_values(by='Patient_Count', ascending=False)
        df_final = df_sorted.head(top_n)
    
    # 8. Save a clean CSV file with the essential columns 
    columns_to_keep = [
        'ssm_id', 'protein_change', 'consequence', 
        'num_ssm_affected_cases', 'sift_impact', 'polyphen_impact'
    ]
    
    # Ensure we only select columns that actually exist in the dataframe
    final_cols = [c for c in columns_to_keep if c in df_final.columns]
    
    df_final[final_cols].to_csv(output_csv, index=False)
    
    how = "requested" if requested else "most frequent"
    print(
        f"Filtering complete: isolated {len(df_final)} {how} missense "
        f"mutations within the kinase domain."
    )

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Filter GDC mutations for docking.')
    parser.add_argument('-i', '--input', required=True, help='Input TSV file from GDC')
    parser.add_argument('-o', '--output', required=True, help='Output CSV file')
    parser.add_argument('-n', '--top', type=int, default=3, help='Maximum number of mutations to keep')
    parser.add_argument('-m', '--mutations', default='',
                        help='Comma-separated substitutions to analyse, e.g. '
                             'E112K,E243K,S115L. Overrides --top; empty means '
                             'select by frequency.')
    args = parser.parse_args()

    requested = [m.strip().upper() for m in args.mutations.split(',') if m.strip()]

    try:
        filter_gdc_mutations(args.input, args.output, args.top, requested)
    except ValueError as error:
        # A stack trace buried in a Nextflow work directory helps nobody; the
        # message already says which name could not be matched.
        raise SystemExit(f"filter_mutations.py: {error}")