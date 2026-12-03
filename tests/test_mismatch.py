import unittest

from numpy import array

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from helpers import graphene, make_cell, quiet
from twist_generator.build import build_bilayer, build_bilayer_aligned
from twist_generator.tools import calc_cell_mismatch, combine_lattice

SQ = lambda a, b=None: make_cell(a, b or a, 90, [(0.1, 0.2, 0.5)])
I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
MSG = '%s principal strain was applied on layer %s to match layer %s'


class CellMismatchTests(unittest.TestCase):
    def test_exact_twist_has_angle_and_no_strain(self):
        basis = array(graphene().basis)
        P1 = array([[3, -1, 0], [1, 2, 0], [0, 0, 1]])
        P2 = array([[3, -2, 0], [2, 1, 0], [0, 0, 1]])
        angle, strains = calc_cell_mismatch(P1.T @ basis, P2.T @ basis)
        self.assertAlmostEqual(abs(angle), 21.787, places=3)
        self.assertAlmostEqual(max(abs(s) for s in strains), 0.0, places=10)

    def test_isotropic_mismatch(self):
        angle, strains = calc_cell_mismatch(SQ(3.0).basis, SQ(3.06).basis)
        self.assertAlmostEqual(angle, 0.0, places=8)
        for s in strains:
            self.assertAlmostEqual(s, 3.0/3.06 - 1, places=10)

    def test_opposite_handedness_raises(self):
        mirrored = [[3., 0., 0.], [0., -3., 0.], [0., 0., 20.]]
        with self.assertRaises(ValueError):
            calc_cell_mismatch(SQ(3.0).basis, mirrored)


class CombineMismatchTests(unittest.TestCase):
    def test_uses_layer_a_cell_and_reports_strain_on_b(self):
        bilayer, out = quiet(combine_lattice, SQ(3.0), SQ(3.06), 3.3)
        self.assertAlmostEqual(bilayer.cell_length()[0], 3.0, places=10)
        self.assertEqual(bilayer.nions, 2)
        self.assertEqual(bilayer.atom[1].position[:2], [0.1, 0.2])
        self.assertIn(MSG % ('-1.9608% / -1.9608%', 'B', 'A'), out)
        self.assertNotIn('WARNING', out)

    def test_use_axis_b_keeps_layer_b_cell(self):
        bilayer, out = quiet(combine_lattice, SQ(3.0), SQ(3.06), 3.3, use_axis='B')
        self.assertAlmostEqual(bilayer.cell_length()[0], 3.06, places=10)
        self.assertIn(MSG % ('2.0000% / 2.0000%', 'A', 'B'), out)

    def test_matched_cells_print_nothing(self):
        _, out = quiet(combine_lattice, SQ(3.0), SQ(3.0), 3.3)
        self.assertEqual(out, '')

    def test_large_mismatch_still_builds_with_warning(self):
        bilayer, out = quiet(combine_lattice, SQ(3.0), SQ(4.5, 3.3), 3.3)
        self.assertIsNotNone(bilayer)
        self.assertTrue(out.startswith('WARNING: large lattice mismatch! '))
        self.assertIn('-9.0909% / -33.3333%', out)

    def test_invalid_use_axis_raises(self):
        with self.assertRaises(ValueError):
            combine_lattice(SQ(3.0), SQ(3.0), 3.3, use_axis='C')


class BuildMessageTests(unittest.TestCase):
    def test_aligned_build_names_the_strained_layer(self):
        _, out = quiet(build_bilayer_aligned, I3, I3, 3.3, SQ(3.0), SQ(3.06), use_axis='A')
        self.assertIn(MSG % ('-1.9608% / -1.9608%', 'B', 'A'), out)

    def test_twist_angle_is_reported(self):
        P1, P2 = [[3, -1, 0], [1, 2, 0], [0, 0, 1]], [[3, -2, 0], [2, 1, 0], [0, 0, 1]]
        _, out = quiet(build_bilayer, P1, P2, 3.35, graphene())
        self.assertIn('The rotation angle is 21.787 deg', out)
        self.assertNotIn('principal strain', out)

    def test_zero_twist_reports_zero_angle(self):
        P = [[2, -1, 0], [1, 1, 0], [0, 0, 1]]
        _, out = quiet(build_bilayer, P, P, 3.35, graphene())
        self.assertIn('The rotation angle is 0.000 deg', out)


if __name__ == '__main__':
    unittest.main()
