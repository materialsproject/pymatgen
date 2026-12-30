"""Regression test: the MP2020 anion correction must not depend on element order."""

from __future__ import annotations

import warnings

from pytest import approx

from pymatgen.analysis.compatibility import MaterialsProject2020Compatibility
from pymatgen.core.entries import ComputedEntry


def _correction(compat, comp):
    entry = ComputedEntry(comp, 0, parameters={"run_type": "GGA"})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)  # oxidation states cannot be guessed
        compat.process_entry(entry)
    return entry.correction


def test_anion_correction_independent_of_element_order():
    # Pd and H share an electronegativity of 2.2, so the anion must not be decided
    # by the order the composition happens to store its elements
    compat = MaterialsProject2020Compatibility(check_potcar=False)

    assert _correction(compat, {"Pd": 1, "H": 1}) == approx(0.0)
    assert _correction(compat, {"H": 1, "Pd": 1}) == approx(0.0)
    # a unique most electronegative element still receives the correction
    assert _correction(compat, {"Li": 1, "H": 1}) == approx(-0.179)
    assert _correction(compat, {"H": 1, "Li": 1}) == approx(-0.179)
    # Si is strictly more electronegative than Ca, so CaSi keeps its Si correction
    assert _correction(compat, {"Ca": 2, "Si": 2}) == approx(0.142)
