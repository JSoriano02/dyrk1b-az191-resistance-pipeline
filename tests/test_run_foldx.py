"""Tests for the FoldX driver helpers (bin/run_foldx.py)."""
import math

import pytest

from run_foldx import detect_chain, parse_dif_file, summarize_ddg

# FoldX writes Dif_*.fxout with a header block and one row per replicate;
# the total energy difference is the second tab-separated column.
DIF_CONTENT = """\
FoldX 4 (c) Copyright

Pdb\ttotal energy\tBackbone Hbond
physical_WT_Repair_1_0.pdb\t1.85\t0.12
physical_WT_Repair_1_1.pdb\t1.91\t0.10
physical_WT_Repair_1_2.pdb\t1.78\t0.14
"""


def test_parses_one_value_per_replicate(tmp_path):
    f = tmp_path / "Dif_x.fxout"
    f.write_text(DIF_CONTENT)
    assert parse_dif_file(f) == [1.85, 1.91, 1.78]


def test_ignores_headers_and_blank_lines(tmp_path):
    f = tmp_path / "Dif_empty.fxout"
    f.write_text("FoldX 4\n\nPdb\ttotal energy\n")
    assert parse_dif_file(f) == []


def test_mean_and_sample_sd():
    mean, sd, n = summarize_ddg([1.0, 2.0, 3.0])
    assert (mean, n) == (2.0, 3)
    assert sd == pytest.approx(1.0)  # sample SD (n-1), not population SD


def test_published_s115l_value_round_trips():
    """The five S115L replicates must still summarise to +1.86 +/- 0.10."""
    mean, sd, n = summarize_ddg([1.76, 1.83, 1.86, 1.93, 1.95])
    assert n == 5
    assert mean == pytest.approx(1.866, abs=0.01)
    assert sd == pytest.approx(0.077, abs=0.01)


def test_single_replicate_has_no_spread():
    assert summarize_ddg([2.5]) == (2.5, 0.0, 1)


def test_no_replicates_gives_nan_not_a_crash():
    """A failed FoldX run must not abort the whole pipeline with ZeroDivisionError."""
    mean, sd, n = summarize_ddg([])
    assert n == 0
    assert math.isnan(mean) and math.isnan(sd)


@pytest.mark.parametrize("chain", ["A", "B", "X"])
def test_detects_whatever_chain_comes_first(tmp_path, chain):
    """
    The FoldX mutation string embeds the chain, and the cleaner keeps the first
    chain found, which is not guaranteed to be 'A'.
    """
    f = tmp_path / "wt.pdb"
    f.write_text(
        f"REMARK ignored\n"
        f"ATOM      1  CA  MET {chain}   1      10.000  10.000  10.000  1.00 20.00           C\n"
    )
    assert detect_chain(f) == chain


def test_structure_without_atoms_raises(tmp_path):
    f = tmp_path / "bad.pdb"
    f.write_text("REMARK nothing here\nEND\n")
    with pytest.raises(ValueError, match="No ATOM records"):
        detect_chain(f)
