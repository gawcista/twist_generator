import sys
from contextlib import redirect_stdout
from io import StringIO
from math import cos, radians, sin
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from numpy import array, linalg, round as np_round

from twist_generator.structure import atomic_structure, atom_unit

GRAPHENE_A = 2.46
GRAPHENE_C = 20.0
GRAPHENE_FRAC = [(1/3, 2/3, 0.5), (2/3, 1/3, 0.5)]


def make_cell(a, b, gamma, positions, c=20.0, element='X'):
    lattice = atomic_structure(mode='empty')
    lattice.title = 'test'
    lattice.frac = 1.0
    g = radians(gamma)
    lattice.basis = [[a, 0., 0.], [b*cos(g), b*sin(g), 0.], [0., 0., c]]
    lattice.elements = [element]
    lattice.natoms = [len(positions)]
    lattice.nions = len(positions)
    lattice.selective_dynamics = 0
    lattice.tag = 'Direct'
    lattice.atom = [atom_unit(list(p), element) for p in positions]
    return lattice


def graphene():
    return make_cell(GRAPHENE_A, GRAPHENE_A, 120, GRAPHENE_FRAC, c=GRAPHENE_C, element='C')


def graphene_poscar(scale=1.0, tag='Direct', suffix='', newline='\n'):
    basis = array(graphene().basis)
    if tag == 'Cartesian':
        positions = array(GRAPHENE_FRAC) @ basis / scale
    else:
        positions = array(GRAPHENE_FRAC)
    lines = ['graphene', '%s' % scale]
    lines += [' %.12f %.12f %.12f' % tuple(v/scale) for v in basis]
    lines += ['C', '2', tag]
    lines += [' %.12f %.12f %.12f%s' % (tuple(p) + (suffix,)) for p in positions]
    return newline.join(lines) + newline


def min_distance(lattice):
    # minimum interatomic distance including in-plane periodic images
    basis = array(lattice.basis, dtype=float)*lattice.frac
    X = array([atom.position for atom in lattice.atom], dtype=float)
    if lattice.tag != 'Direct':
        X = X @ linalg.inv(basis)
    shifts = array([[i, j, 0] for i in range(-2, 3) for j in range(-2, 3)], dtype=float)
    best = float('inf')
    for i in range(len(X)):
        d = X - X[i]
        d[:, :2] -= np_round(d[:, :2])
        r = linalg.norm((d[:, None, :] + shifts[None, :, :]) @ basis, axis=2)
        r[i, 12] = float('inf')  # zero shift on itself
        best = min(best, r.min())
    return best


def quiet(fn, *args, **kwargs):
    buf = StringIO()
    with redirect_stdout(buf):
        result = fn(*args, **kwargs)
    return result, buf.getvalue()
