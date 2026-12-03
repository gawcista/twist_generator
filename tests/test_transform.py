import unittest

from numpy import array, linalg

from helpers import graphene, min_distance, quiet

HEX = lambda m, n: [[m, -n, 0], [n, m-n, 0], [0, 0, 1]]


def wrap(v):
    return round((v + 0.5) % 1.0 - 0.5, 8) % 1.0


class TransformTests(unittest.TestCase):
    def check(self, lattice, P):
        new, _ = quiet(lattice.transform, P)
        self.assertEqual(new.nions, abs(round(linalg.det(array(P))))*lattice.nions)
        self.assertAlmostEqual(min_distance(new), 2.46/3**0.5, places=6)
        return new

    def test_hexagonal_family_atom_count(self):
        for m, n in [(1, 0), (2, 1), (3, 1), (3, -2), (7, 6), (13, 12)]:
            self.check(graphene(), HEX(m, n))

    def test_sheared_and_elongated_cells(self):
        for P in ([[1, 0, 0], [7, 1, 0], [0, 0, 1]],
                  [[1, 5, 0], [0, 1, 0], [0, 0, 1]],
                  [[3, 7, 0], [2, 5, 0], [0, 0, 1]],
                  [[1, 0, 0], [0, 12, 0], [0, 0, 1]]):
            self.check(graphene(), P)

    def test_left_handed_matrix(self):
        self.check(graphene(), [[0, 1, 0], [1, 0, 0], [0, 0, 1]])

    def test_positions_outside_unit_cell(self):
        lattice = graphene()
        lattice.atom[0].position = [1/3 - 1, 2/3 + 2, 0.5]
        self.check(lattice, HEX(3, 1))

    def test_singular_matrix_raises(self):
        with self.assertRaises(ValueError):
            quiet(graphene().transform, [[1, 1, 0], [1, 1, 0], [0, 0, 1]])

    def test_cartesian_structure_gives_same_result(self):
        cart = graphene()
        cart.direct2cart()
        self.check(cart, HEX(3, 1))

    def test_translation_shifts_new_fractional_coordinates(self):
        base, _ = quiet(graphene().transform, HEX(2, 1))
        moved, _ = quiet(graphene().transform, HEX(2, 1), [0.25, 0.1, 0.])
        expected = sorted((wrap(a.position[0] + 0.25), wrap(a.position[1] + 0.1)) for a in base.atom)
        actual = sorted((wrap(a.position[0]), wrap(a.position[1])) for a in moved.atom)
        self.assertEqual(len(actual), len(expected))
        for (x, y), (ex, ey) in zip(actual, expected):
            self.assertAlmostEqual(x, ex, places=8)
            self.assertAlmostEqual(y, ey, places=8)

    def test_selective_dynamics_flags_follow_atoms(self):
        lattice = graphene()
        lattice.atom[0].dynamics = ['F', 'F', 'F']
        new, _ = quiet(lattice.transform, HEX(2, 1))
        self.assertEqual(sum(a.dynamics == ['F', 'F', 'F'] for a in new.atom), 3)


if __name__ == '__main__':
    unittest.main()
