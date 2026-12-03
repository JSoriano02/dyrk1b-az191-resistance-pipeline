#!/usr/bin/env python3
import csv
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import argparse


def parse_dif_file(dif_path: Path) -> list[float]:
    """Extracts ΔΔG values (total energy, column 1) from a FoldX Dif_ output file."""
    ddg_values = []
    with open(dif_path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("Pdb"):
                continue
            parts = line.split("\t")
            if len(parts) >= 2:
                try:
                    ddg_values.append(float(parts[1]))
                except ValueError:
                    pass
    return ddg_values


def detect_chain(pdb_path: Path) -> str:
    """
    Returns the chain identifier of the first ATOM record.

    FoldX mutation strings embed the chain (e.g. "EA112K"). clean_pdb_foldx.py
    keeps whichever chain appears first, which is not necessarily 'A', so the
    chain is read back from the structure instead of being assumed.
    """
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM  "):
                return line[21]
    raise ValueError(f"No ATOM records found in {pdb_path}")


def summarize_ddg(values: list[float]) -> tuple[float, float, int]:
    """
    Returns (mean, sample standard deviation, n) for a list of replicate ddG values.

    With a single replicate the SD is 0.0; with none, both are NaN.
    """
    n = len(values)
    if n == 0:
        return float("nan"), float("nan"), 0
    mean = sum(values) / n
    if n == 1:
        return mean, 0.0, 1
    sd = math.sqrt(sum((v - mean) ** 2 for v in values) / (n - 1))
    return mean, sd, n


def prepare_foldx_and_run(mutations_csv: str, wt_pdb: str, runs: int = 5) -> None:
    df = pd.read_csv(mutations_csv)

    print(f"Repairing Wild-Type structure: {wt_pdb}...")
    subprocess.run(["foldx", "--command=RepairPDB", f"--pdb={wt_pdb}"], check=True)

    repaired_pdb = wt_pdb.replace(".pdb", "_Repair.pdb")
    repaired_base = Path(repaired_pdb).stem  # e.g. physical_WT_Repair

    chain = detect_chain(Path(wt_pdb))
    print(f"Chain detected in {wt_pdb}: {chain}")

    summary_rows = []

    for _, row in df.iterrows():
        prot_change = str(row['protein_change'])
        match = re.search(r'([A-Z])(\d+)([A-Z])', prot_change.split()[-1])

        if not match:
            continue

        wt_aa, pos, mut_aa = match.groups()
        foldx_mut = f"{wt_aa}{chain}{pos}{mut_aa}"
        variant_name = f"{wt_aa}{pos}{mut_aa}"

        # Named after the variant, not the position: two different mutations at
        # the same residue would otherwise overwrite each other's mutant file.
        mutant_file = f"individual_list_{variant_name}.txt"
        with open(mutant_file, "w") as f:
            f.write(f"{foldx_mut};\n")

        print(f"Building mutant {variant_name} ({runs} replicas)...")
        subprocess.run([
            "foldx",
            "--command=BuildModel",
            f"--pdb={repaired_pdb}",
            f"--mutant-file={mutant_file}",
            f"--numberOfRuns={runs}",
        ], check=True)

        # FoldX appends rows to the same Dif_ file on repeated calls from the same directory;
        # delete it after reading to avoid double-counting across mutants.
        dif_file = Path(f"Dif_{repaired_base}.fxout")
        ddg_values = []
        if dif_file.exists():
            ddg_values = parse_dif_file(dif_file)
            dif_file.unlink()
        else:
            print(f"Warning: {dif_file} not found for {variant_name}")

        replicas_csv = f"{variant_name}_ddg_replicas.csv"
        with open(replicas_csv, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["replica", "ddg_kcal_mol"])
            for i, val in enumerate(ddg_values, 1):
                writer.writerow([i, val])

        mean, sd, n = summarize_ddg(ddg_values)

        summary_rows.append({
            "variant":    variant_name,
            "ddg_mean":   round(mean, 4),
            "ddg_sd":     round(sd, 4),
            "n_replicas": n,
        })

        print(f"  {variant_name}: ΔΔG = {mean:.3f} ± {sd:.3f} kcal/mol ({n} replicas)")

        # Rename the N replicas to the *_mutant.pdb pattern expected by Nextflow.
        # FoldX with --numberOfRuns N generates {base}_1_0.pdb … {base}_1_{N-1}.pdb.
        for i in range(runs):
            src = Path(f"{repaired_base}_1_{i}.pdb")
            dst = Path(f"{variant_name}_rep{i}_mutant.pdb")
            if src.exists():
                shutil.move(str(src), str(dst))
                print(f"  Replica {i} saved as {dst.name}")
            else:
                print(f"  Warning: replica {i} not found ({src})")

    summary_csv = "foldx_ddg_summary.csv"
    with open(summary_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["variant", "ddg_mean", "ddg_sd", "n_replicas"])
        writer.writeheader()
        writer.writerows(summary_rows)

    print(f"\nΔΔG summary saved to {summary_csv}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Run FoldX mutagenesis with replicas.')
    parser.add_argument('-i', '--input', required=True, help='Mutations CSV')
    parser.add_argument('-p', '--pdb',   required=True, help='Cleaned WT PDB')
    parser.add_argument('-n', '--runs',  type=int, default=5,
                        help='Number of FoldX BuildModel replicas (default: 5)')

    args = parser.parse_args()
    prepare_foldx_and_run(args.input, args.pdb, args.runs)
