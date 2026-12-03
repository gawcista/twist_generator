import os
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

from helpers import graphene, make_cell, quiet
from twist_generator import search
from twist_generator.generator import generate_square_100
from twist_generator.search import search_aligned, search_hexagonal_210, search_square_100, search_square_110
from twist_generator.structure import atomic_structure

SQ = lambda: make_cell(3.0, 3.0, 90, [(0, 0, 0.5)])


class SearchTests(unittest.TestCase):
    def rows_equal(self, rows, expected):
        self.assertEqual([(r[0], r[1], r[3]) for r in rows], [(e[0], e[1], e[3]) for e in expected])
        for r, e in zip(rows, expected):
            self.assertAlmostEqual(r[2], e[2], places=3)

    def test_square_100_skips_non_primitive_cells_by_default(self):
        rows, _ = quiet(search_square_100, 3, SQ())
        self.rows_equal(rows, [(2, 1, 53.130, 10), (3, 2, 67.380, 26)])

    def test_square_100_can_list_all_cells(self):
        rows, _ = quiet(search_square_100, 3, SQ(), primitive_only=False)
        self.rows_equal(rows, [(2, 1, 53.130, 10), (3, 1, 36.870, 20), (3, 2, 67.380, 26)])

    def test_square_110(self):
        rows, _ = quiet(search_square_110, 3, SQ())
        self.rows_equal(rows, [(2, 1, 36.870, 10), (3, 2, 22.620, 26)])

    def test_square_210_is_gone(self):
        self.assertFalse(hasattr(search, 'search_square_210'))

    def test_hexagonal_counts_both_layers(self):
        rows, _ = quiet(search_hexagonal_210, 3, graphene())
        self.assertIn((3, 1, 28), [(r[0], r[1], r[3]) for r in rows])

    def test_printed_table_matches_rows(self):
        rows, out = quiet(search_square_100, 3, SQ())
        self.assertEqual(out.splitlines()[0], '2\t1\t53.130\t10')

    def test_written_files_match_table(self):
        cwd = os.getcwd()
        for fn, lattice in ((search_square_100, SQ()), (search_square_110, SQ()), (search_hexagonal_210, graphene())):
            with TemporaryDirectory() as tmpdir:
                os.chdir(tmpdir)
                try:
                    rows, _ = quiet(fn, 3 if fn is not search_hexagonal_210 else 2, lattice, writeflag=True)
                    self.assertTrue(rows)
                    for m, n, angle, natoms in rows:
                        path = '%.3f_%d_m%d_n%d.vasp' % (angle, natoms, m, n)
                        self.assertTrue(Path(path).exists(), (fn.__name__, path))
                        self.assertEqual(atomic_structure(path).nions, natoms)
                    # one file per row: (m, n) and (m, m-n) no longer overwrite each other
                    self.assertEqual(len(list(Path('.').glob('*.vasp'))), len(rows))
                finally:
                    os.chdir(cwd)

    def test_generators_return_the_structure(self):
        with TemporaryDirectory() as tmpdir:
            bilayer, _ = quiet(generate_square_100, 2, 1, SQ(), filename=str(Path(tmpdir) / 'out.vasp'))
        self.assertIsInstance(bilayer, atomic_structure)
        self.assertEqual(bilayer.nions, 10)

    def test_aligned_returns_rows(self):
        wide = make_cell(4.5, 4.5, 90, [(0, 0, 0.5)])
        rows, _ = quiet(search_aligned, 3, SQ(), wide)
        self.assertEqual([r[:2] for r in rows], [(3, 2)])
        self.assertAlmostEqual(rows[0][2], 9.0, places=10)
        self.assertAlmostEqual(rows[0][3], 0.0, places=10)


if __name__ == '__main__':
    unittest.main()
