import os
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

from helpers import graphene, make_cell, min_distance, quiet
from twist_generator.generator import generate_rectangular_100, generate_square_100
from twist_generator.search import search_rectangular_100
from twist_generator.structure import atomic_structure

EXACT = lambda: make_cell(3.0, 3.0*2**0.5, 90, [(0, 0, 0.5)])  # b^2/a^2 = 2
BP = lambda: make_cell(3.30, 4.62, 90, [(0, 0, 0.5)])  # phosphorene-like cell


class RectangularSearchTests(unittest.TestCase):
    def test_exact_lattice_has_zero_strain_rows(self):
        rows, _ = quiet(search_rectangular_100, 2, EXACT())
        self.assertEqual([r[:4] for r in rows], [(1, 1, 2, 1), (1, 2, 4, 1), (2, 1, 1, 1)])
        for row, angle, natoms in zip(rows, (109.471, 141.058, 70.529), (6, 18, 6)):
            self.assertAlmostEqual(row[4], angle, places=3)
            self.assertEqual(row[5], natoms)
            self.assertAlmostEqual(row[6], 0.0, places=10)

    def test_strained_candidates_respect_tolerance(self):
        rows, _ = quiet(search_rectangular_100, 4, BP())
        self.assertEqual(len(rows), 11)
        self.assertTrue(all(abs(r[6]) < 0.01 for r in rows))
        row = [r for r in rows if r[:4] == (2, 1, 1, 1)][0]
        self.assertAlmostEqual(row[4], 70.530, places=3)
        self.assertEqual(row[5], 6)
        self.assertAlmostEqual(abs(row[6]), 0.00957, places=4)

    def test_tighter_tolerance_removes_strained_rows(self):
        rows, _ = quiet(search_rectangular_100, 2, BP(), strain_tol=1e-6)
        self.assertEqual(rows, [])

    def test_rotated_lattice_gives_same_rows(self):
        rotated = BP()
        rotated.basis = [[0., 3.30, 0.], [-4.62, 0., 0.], [0., 0., 20.]]
        a, _ = quiet(search_rectangular_100, 3, BP())
        b, _ = quiet(search_rectangular_100, 3, rotated)
        self.assertEqual([r[:4] for r in a], [r[:4] for r in b])

    def test_non_rectangular_lattice_raises(self):
        with self.assertRaises(ValueError):
            search_rectangular_100(2, graphene())

    def test_printed_row_format(self):
        _, out = quiet(search_rectangular_100, 2, EXACT())
        self.assertEqual(out.splitlines()[0], '1\t1\t2\t1\t109.471\t6\t0.000%')

    def test_written_files_match_table(self):
        cwd = os.getcwd()
        with TemporaryDirectory() as tmpdir:
            os.chdir(tmpdir)
            try:
                rows, _ = quiet(search_rectangular_100, 2, EXACT(), writeflag=True)
                for m, n, p, q, angle, natoms, _ in rows:
                    path = '%.3f_%d_m%d_n%d_p%d_q%d.vasp' % (angle, natoms, m, n, p, q)
                    self.assertTrue(Path(path).exists(), path)
                    self.assertEqual(atomic_structure(path).nions, natoms)
                self.assertEqual(len(list(Path('.').glob('*.vasp'))), len(rows))
            finally:
                os.chdir(cwd)


class RectangularGeneratorTests(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_generator_exact_case(self):
        bilayer, out = quiet(generate_rectangular_100, 2, 1, 1, 1, EXACT(), filename=str(self.dir / 'a.vasp'))
        self.assertEqual(bilayer.nions, 6)
        self.assertIn('The rotation angle is 70.529 deg', out)
        self.assertNotIn('principal strain', out)
        self.assertAlmostEqual(min_distance(bilayer), 3.0, places=6)

    def test_generator_reports_strain_for_inexact_case(self):
        _, out = quiet(generate_rectangular_100, 2, 1, 1, 1, BP(), filename=str(self.dir / 'a.vasp'))
        self.assertIn('The rotation angle is 70.530 deg', out)
        self.assertIn('principal strain was applied on layer B to match layer A', out)

    def test_reduces_to_square_100(self):
        square = make_cell(3.0, 3.0, 90, [(0, 0, 0.5)])
        tmp_a, tmp_b = self.dir / 'a.vasp', self.dir / 'b.vasp'
        quiet(generate_rectangular_100, 3, 2, 2, 3, square, filename=str(tmp_a))
        quiet(generate_square_100, 3, 2, square, filename=str(tmp_b))
        self.assertEqual(tmp_a.read_text(), tmp_b.read_text())


if __name__ == '__main__':
    unittest.main()
