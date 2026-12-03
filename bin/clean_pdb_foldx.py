#!/usr/bin/env python3
"""
clean_pdb_foldx.py
Strict PDB cleaner designed specifically to prevent FoldX 4 parsing crashes.

Cleaning policy
---------------
Only ATOM records are kept, and only those belonging to the first chain found,
to the primary alternate conformation and to one of the 20 canonical amino
acids. Every HETATM record is therefore discarded: the ligand, waters, metal
ions and any modified residue (PTR, SEP, TPO, MSE, CSO ...), since the PDB
format stores modified residues as HETATM.

Modified residues are dropped rather than back-converted to their standard
counterparts. This is deliberate: it is the behaviour the published results
were produced with, and back-converting would silently change the input
structure FoldX sees. Converting them instead would be a methodological
change, not a bug fix.
"""

import argparse
import sys

# The 20 standard amino acids accepted by FoldX
VALID_RES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}

# Alternate-conformation flags treated as the primary conformation
PRIMARY_ALTLOC = {" ", "A", "1"}


def clean_for_foldx(input_pdb: str, output_pdb: str) -> None:
    first_chain = None

    try:
        with open(input_pdb, "r") as fin, open(output_pdb, "w") as fout:
            for line in fin:
                # HETATM records (ligand, waters, ions, modified residues) are
                # not written out; see the cleaning policy in the module docstring.
                if not line.startswith("ATOM  "):
                    continue

                # 1. Keep only the primary alternate conformation
                if line[16] not in PRIMARY_ALTLOC:
                    continue

                # 2. Isolate the first chain only, to avoid multimer clashes
                chain = line[21]
                if first_chain is None:
                    first_chain = chain
                if chain != first_chain:
                    continue

                # 3. Skip anything that is not a canonical amino acid
                if line[17:20].strip() not in VALID_RES:
                    continue

                # 4. Erase the alt_loc flag to prevent FoldX from getting confused
                line = line[:16] + " " + line[17:]

                # 5. CRITICAL FIX: enforce a strict 80-character line width
                fout.write(line.rstrip("\r\n").ljust(80) + "\n")

            # Conclude the PDB file correctly
            fout.write("TER\nEND\n")

    except IOError as error:
        print(f"Error processing PDB: {error}")
        sys.exit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Strict PDB cleaner for FoldX compatibility")
    parser.add_argument("-i", "--input", required=True, help="Input raw PDB file")
    parser.add_argument("-o", "--output", required=True, help="Output cleaned PDB file")
    args = parser.parse_args()

    clean_for_foldx(args.input, args.output)
