from __future__ import annotations

from pytest import approx

import numpy as np

from pymatgen.analysis.solar.slme import optics, parse_dielectric_data, slme, to_matrix
from pymatgen.util.testing import MatSciTest
from tests.testing import TEST_FILES_DIR

TEST_DIR = f"{TEST_FILES_DIR}/analysis/solar"


class TestSolar(MatSciTest):
    def test_slme_from_vasprun(self):
        en, abz, dir_gap, indir_gap = optics(f"{TEST_DIR}/vasprun.xml")
        abz *= 100.0
        eff = slme(en, abz, indir_gap, indir_gap, plot_current_voltage=False)
        assert eff == approx(27.729, abs=1e-2)
        assert dir_gap == approx(0.85389999, abs=1e-6)

    def test_to_matrix_and_parse_dielectric_data(self):
        mat = to_matrix(1.0, 2.0, 3.0, 0.5, 0.25, 0.1)
        assert mat.shape == (3, 3)
        assert np.allclose(mat, mat.T)
        assert mat[0, 1] == 0.5
        assert mat[1, 2] == 0.25
        assert mat[0, 2] == 0.1

        eigs = parse_dielectric_data([[2.0, 3.0, 4.0, 0.0, 0.0, 0.0]])
        assert eigs.shape == (1, 3)
        assert np.isrealobj(eigs)
        assert np.allclose(eigs[0], [2.0, 3.0, 4.0])
