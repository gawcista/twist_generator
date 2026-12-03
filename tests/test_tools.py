import unittest
from itertools import product
from pathlib import Path

from numpy import array

import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

from helpers import graphene, make_cell, quiet
from twist_generator import build
from twist_generator.structure import atom_unit
from twist_generator.tools import calc_angle, calc_mismatch


class SmallFixTests(unittest.TestCase):
    def test_calc_angle_of_parallel_vectors_is_not_nan(self):
        basis = array(graphene().basis)
        for m, n in product(range(1, 8), repeat=2):
            v = (m*basis[0] + n*basis[1]).tolist()
            self.assertAlmostEqual(calc_angle(v, v), 0.0, places=5)

    def test_calc_mismatch_reports_anisotropic_strain(self):
        ref = make_cell(3.0, 5.0, 90, [(0, 0, 0.5)])
        other = make_cell(3.0, 4.0, 90, [(0, 0, 0.5)])
        _, out = quiet(calc_mismatch, ref, other)
        self.assertNotIn('biaxial', out)
        self.assertIn('25.0000% strain should be applied on b!', out)

    def test_atom_unit_defaults_are_not_shared(self):
        a, b = atom_unit(), atom_unit()
        a.dynamics[0] = 'F'
        self.assertEqual(b.dynamics, ['T', 'T', 'T'])
        self.assertIsNot(a.position, b.position)

    def test_trilayer_builder_defined_once(self):
        source = Path(build.__file__).read_text()
        self.assertEqual(source.count('def build_trilayer_ABC_hex'), 1)


if __name__ == '__main__':
    unittest.main()
