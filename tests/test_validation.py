import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from numpy import array, linalg

from helpers import graphene, make_cell, quiet
from twist_generator.generator import (generate_bilayer, generate_hexagonal_210, generate_rectangular_100,
                                       generate_square_100, generate_square_110)
from twist_generator.search import (search_hexagonal_210, search_rectangular_100, search_square_100,
                                    search_square_110)

SQ = lambda: make_cell(3.0, 3.0, 90, [(0, 0, 0.5)])
BP = lambda: make_cell(3.30, 4.62, 90, [(0, 0, 0.5)])
G60 = lambda: make_cell(2.46, 2.46, 60, [(1/3, 1/3, 0.5), (2/3, 2/3, 0.5)], element='C')
OUT = '/dev/null'


class LatticeTypeTests(unittest.TestCase):
    def test_hexagonal_family_rejects_other_cells(self):
        for lattice in (G60(), SQ(), BP()):
            with self.assertRaisesRegex(ValueError, 'hexagonal'):
                quiet(generate_hexagonal_210, 3, 1, lattice, filename=OUT)
            with self.assertRaisesRegex(ValueError, 'hexagonal'):
                quiet(search_hexagonal_210, 3, lattice)

    def test_square_families_reject_other_cells(self):
        for lattice in (graphene(), BP()):
            for generate, search in ((generate_square_100, search_square_100), (generate_square_110, search_square_110)):
                with self.assertRaisesRegex(ValueError, 'square'):
                    quiet(generate, 2, 1, lattice, filename=OUT)
                with self.assertRaisesRegex(ValueError, 'square'):
                    quiet(search, 3, lattice)

    def test_rectangular_family_rejects_oblique_cells(self):
        with self.assertRaisesRegex(ValueError, 'rectangular'):
            quiet(generate_rectangular_100, 2, 1, 1, 1, graphene(), filename=OUT)
        with self.assertRaisesRegex(ValueError, 'rectangular'):
            quiet(search_rectangular_100, 2, graphene())

    def test_slightly_distorted_cell_is_accepted(self):
        distorted = make_cell(2.46, 2.46*1.002, 120.05, [(1/3, 2/3, 0.5), (2/3, 1/3, 0.5)], element='C')
        bilayer, out = quiet(generate_hexagonal_210, 3, 1, distorted, filename=OUT)
        self.assertEqual(bilayer.nions, 28)
        self.assertIn('principal strain was applied on layer B', out)
        self.assertNotIn('WARNING', out)


class HandednessTests(unittest.TestCase):
    def test_left_handed_matrix_is_rejected_by_transform(self):
        with self.assertRaisesRegex(ValueError, 'right-handed'):
            quiet(graphene().transform, [[0, 1, 0], [1, 0, 0], [0, 0, 1]])

    def test_left_handed_matrix_is_rejected_by_generate_bilayer(self):
        P1 = [[2, -1, 0], [1, 2, 0], [0, 0, 1]]
        P2 = [[2, 1, 0], [1, -2, 0], [0, 0, 1]]
        with self.assertRaisesRegex(ValueError, 'right-handed'):
            quiet(generate_bilayer, P1, P2, SQ(), filename=OUT)


class SearchSignatureTests(unittest.TestCase):
    def test_rectangular_options_are_keyword_only(self):
        with self.assertRaises(TypeError):
            quiet(search_rectangular_100, 2, BP(), True)


class TransformAccuracyTests(unittest.TestCase):
    def test_atoms_near_cell_faces_are_not_displaced(self):
        origin = array([0.123456, 0.2345678])
        lattice = make_cell(2.46, 2.46, 120, [(origin[0], origin[1], 0.5)], element='C')
        old_basis = array(lattice.basis)[:2, :2]
        for m, n in [(41, 20), (30, 29), (37, 11), (53, 17)]:
            new, _ = quiet(lattice.transform, [[m, -n, 0], [n, m-n, 0], [0, 0, 1]])
            self.assertEqual(new.nions, m*m - m*n + n*n)
            cart = array([a.position[:2] for a in new.atom]) @ array(new.basis)[:2, :2]
            shift = cart @ linalg.inv(old_basis) - origin
            offset = linalg.norm((shift - shift.round()) @ old_basis, axis=1)
            self.assertLess(offset.max(), 1e-8, (m, n))

    def test_transform_prints_nothing_for_a_supercell(self):
        _, out = quiet(graphene().transform, [[2, -1, 0], [1, 1, 0], [0, 0, 1]])
        self.assertEqual(out, '')


if __name__ == '__main__':
    unittest.main()
