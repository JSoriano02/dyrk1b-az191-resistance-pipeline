"""Tests for the GDC mutation filter (bin/filter_mutations.py)."""
import pytest

from filter_mutations import KINASE_DOMAIN_END, KINASE_DOMAIN_START, extract_position


@pytest.mark.parametrize(
    "protein_change, expected",
    [
        ("DYRK1B p.E112K", 112),
        ("DYRK1B p.E243K", 243),
        ("DYRK1B p.S115L", 115),
        ("DYRK1B p.R1K", 1),          # single-digit position
        ("DYRK1B p.M1000V", 1000),    # four-digit position
    ],
)
def test_extracts_the_residue_number(protein_change, expected):
    assert extract_position(protein_change) == expected


@pytest.mark.parametrize(
    "bad_input",
    [
        "",             # empty
        "DYRK1B",       # only one field, no change string
        "DYRK1B p.EK",  # no digits in the change
        None,           # missing value coming from pandas
        float("nan"),   # pandas NaN
    ],
)
def test_unparseable_values_return_minus_one(bad_input):
    """-1 is the sentinel that drops the row at the kinase-domain filter."""
    assert extract_position(bad_input) == -1


def test_sentinel_is_rejected_by_the_domain_filter():
    """The sentinel must fall outside the kinase domain, or bad rows survive."""
    assert not (KINASE_DOMAIN_START <= -1 <= KINASE_DOMAIN_END)


def test_kinase_domain_matches_the_published_boundaries():
    assert (KINASE_DOMAIN_START, KINASE_DOMAIN_END) == (78, 442)
