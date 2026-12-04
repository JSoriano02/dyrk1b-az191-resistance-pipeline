"""Tests for the GDC mutation filter (bin/filter_mutations.py)."""
import pytest

import pandas as pd

from filter_mutations import (
    KINASE_DOMAIN_END,
    KINASE_DOMAIN_START,
    extract_position,
    extract_substitution,
    select_requested,
)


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


@pytest.mark.parametrize(
    "protein_change, expected",
    [
        ("DYRK1B E112K", "E112K"),      # as the portal export writes it
        ("DYRK1B p.E112K", "E112K"),    # as the API writes it
        ("DYRK1B S115L", "S115L"),
        ("DYRK1B A334=", ""),           # synonymous, no second residue
        ("DYRK1B", ""),                 # no change string at all
        ("", ""),
    ],
)
def test_reads_the_bare_substitution(protein_change, expected):
    assert extract_substitution(protein_change) == expected


def _table(*changes):
    return pd.DataFrame({"protein_change": [f"DYRK1B {c}" for c in changes]})


def test_requested_mutations_come_back_in_the_order_asked_for():
    """The table's own order must not decide which variants are analysed."""
    df = _table("R252H", "E112K", "R277H", "E243K", "S115L")
    picked = select_requested(df, ["E112K", "E243K", "S115L"])
    assert list(picked["Substitution"]) == ["E112K", "E243K", "S115L"]


def test_a_name_that_is_not_in_the_table_stops_the_run():
    """Silently analysing two of three requested mutations would be worse."""
    df = _table("E112K", "E243K")
    with pytest.raises(ValueError, match="S115L"):
        select_requested(df, ["E112K", "E243K", "S115L"])


def test_duplicated_rows_for_one_substitution_are_collapsed():
    df = _table("E112K", "E112K")
    assert len(select_requested(df, ["E112K"])) == 1
