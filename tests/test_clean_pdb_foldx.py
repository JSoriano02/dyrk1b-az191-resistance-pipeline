"""Tests for the FoldX PDB cleaner (bin/clean_pdb_foldx.py)."""
import pytest

from clean_pdb_foldx import clean_for_foldx

# A miniature PDB exercising every branch of the cleaner: two chains, an
# alternate conformation, a modified residue (PTR, stored as HETATM like all
# modified residues), a metal ion, a water and the ligand.
SAMPLE_PDB = """\
ATOM      1  N   MET A   1      10.000  10.000  10.000  1.00 20.00           N
ATOM      2  CA  MET A   1      11.000  10.000  10.000  1.00 20.00           C
ATOM      3  CA AGLU A   2      12.000  10.000  10.000  0.60 20.00           C
ATOM      4  CA BGLU A   2      12.500  10.000  10.000  0.40 20.00           C
HETATM    5  CA  PTR A 273      20.000  20.000  20.000  1.00 25.00           C
HETATM    6 MN    MN A 301      30.000  30.000  30.000  1.00 30.00          MN
HETATM    7  O   HOH A 401      40.000  40.000  40.000  1.00 35.00           O
HETATM    8  C1  QS0 A 501      50.000  50.000  50.000  1.00 15.00           C
ATOM      9  CA  LYS B   1      60.000  60.000  60.000  1.00 20.00           C
"""


@pytest.fixture
def cleaned(tmp_path):
    """Runs the cleaner on SAMPLE_PDB and returns the output lines."""
    src = tmp_path / "in.pdb"
    dst = tmp_path / "out.pdb"
    src.write_text(SAMPLE_PDB)
    clean_for_foldx(str(src), str(dst))
    return dst.read_text().splitlines()


def test_keeps_canonical_atoms_of_the_first_chain(cleaned):
    atoms = [l for l in cleaned if l.startswith("ATOM  ")]
    assert len(atoms) == 3  # 2 x MET + the primary GLU conformation


def test_drops_the_second_chain(cleaned):
    """Only the first chain survives, to avoid multimer clashes in FoldX."""
    assert not any(" LYS " in l for l in cleaned)
    assert all(l[21] == "A" for l in cleaned if l.startswith("ATOM  "))


def test_keeps_only_the_primary_alternate_conformation(cleaned):
    glu = [l for l in cleaned if " GLU " in l]
    assert len(glu) == 1
    assert glu[0][30:38].strip() == "12.000"  # conformation A, not B


def test_blanks_the_altloc_column(cleaned):
    """FoldX misreads records that still carry an altLoc flag."""
    assert all(l[16] == " " for l in cleaned if l.startswith("ATOM  "))


@pytest.mark.parametrize("hetatm_residue", ["PTR", "MN", "HOH", "QS0"])
def test_discards_every_hetatm_record(cleaned, hetatm_residue):
    """
    Ligand, waters, ions and modified residues are all HETATM and are removed.

    This pins the documented policy: PTR is DROPPED, not back-converted to TYR.
    If someone later makes the cleaner convert modified residues, this test
    fails on purpose, because that silently changes the structure FoldX sees
    and therefore the published results.
    """
    assert not any(hetatm_residue in l for l in cleaned)


def test_no_tyr_appears_from_a_phosphotyrosine(cleaned):
    assert not any(" TYR " in l for l in cleaned)


def test_every_line_is_padded_to_80_characters(cleaned):
    """The strict width is the fix that stops FoldX 4 from crashing."""
    assert all(len(l) == 80 for l in cleaned if l.startswith("ATOM  "))


def test_file_is_terminated_correctly(cleaned):
    assert cleaned[-2:] == ["TER", "END"]


def test_empty_input_still_produces_a_valid_terminator(tmp_path):
    src, dst = tmp_path / "e.pdb", tmp_path / "e_out.pdb"
    src.write_text("")
    clean_for_foldx(str(src), str(dst))
    assert dst.read_text() == "TER\nEND\n"
