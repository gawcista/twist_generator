import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

from helpers import graphene_poscar, min_distance, quiet
from twist_generator.generator import generate_hexagonal_210
from twist_generator.structure import atomic_structure

GRAPHENE_LENGTHS = [2.46, 2.46, 20.0]


def read(text):
    with TemporaryDirectory() as tmpdir:
        path = Path(tmpdir) / 'POSCAR'
        path.write_bytes(text.encode())
        return atomic_structure(str(path))


class ReadNormalizationTests(unittest.TestCase):
    def assert_lengths(self, lattice, expected, places=8):
        for value, e in zip(lattice.cell_length(), expected):
            self.assertAlmostEqual(value, e, places=places)

    def test_title_is_kept_intact(self):
        self.assertEqual(read(graphene_poscar()).title, 'graphene')
        self.assertEqual(read(graphene_poscar(newline='\r\n')).title, 'graphene')

    def test_cartesian_input_is_converted_to_direct(self):
        lat = read(graphene_poscar(tag='Cartesian'))
        self.assertEqual(lat.tag, 'Direct')
        for atom, expected in zip(lat.atom, [(1/3, 2/3, 0.5), (2/3, 1/3, 0.5)]):
            for x, e in zip(atom.position, expected):
                self.assertAlmostEqual(x, e, places=8)

    def test_scale_factor_is_applied_to_basis(self):
        for tag in ('Direct', 'Cartesian'):
            lat = read(graphene_poscar(scale=2.0, tag=tag))
            self.assertEqual(lat.frac, 1.0)
            self.assert_lengths(lat, GRAPHENE_LENGTHS)
            self.assertAlmostEqual(min_distance(lat), 2.46/3**0.5, places=6)

    def test_negative_scale_factor_sets_cell_volume(self):
        volume = 2.46*2.46*(3**0.5/2)*20.0
        text = graphene_poscar(scale=2.0).replace('\n2.0\n', '\n-%.10f\n' % volume, 1)
        lat = read(text)
        self.assert_lengths(lat, GRAPHENE_LENGTHS, places=6)

    def test_position_lines_with_trailing_labels(self):
        lat = read(graphene_poscar(suffix=' C'))
        self.assertEqual(lat.nions, 2)

    def test_coordinate_tag_follows_vasp_rule(self):
        direct = read(graphene_poscar().replace('Direct', 'Fractional'))
        self.assertEqual((direct.tag, direct.nions), ('Direct', 2))
        cart = read(graphene_poscar(tag='Cartesian').replace('Cartesian', 'k'))
        self.assertAlmostEqual(min_distance(cart), 2.46/3**0.5, places=6)

    def test_vasp4_without_element_line_raises(self):
        with self.assertRaisesRegex(ValueError, 'element'):
            read(graphene_poscar().replace('\nC\n', '\n', 1))

    def test_poscar_round_trip(self):
        lat = read(graphene_poscar())
        with TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / 'out.vasp'
            lat.print_POSCAR(str(path))
            again = atomic_structure(str(path))
        self.assertEqual((again.elements, again.natoms, again.title), (lat.elements, lat.natoms, lat.title))
        for row, expected in zip(again.basis, lat.basis):
            for x, e in zip(row, expected):
                self.assertAlmostEqual(x, e, places=10)
        for atom, expected in zip(again.atom, lat.atom):
            for x, e in zip(atom.position, expected.position):
                self.assertAlmostEqual(x, e, places=10)

    def test_generate_from_scaled_input_gives_real_lattice(self):
        lat = read(graphene_poscar(scale=2.0))
        with TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / 'out.vasp'
            quiet(generate_hexagonal_210, 3, 1, lat, filename=str(path))
            out = atomic_structure(str(path))
        self.assertAlmostEqual(out.cell_length()[0], 2.46*7**0.5, places=6)


if __name__ == '__main__':
    unittest.main()
