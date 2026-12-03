# TwistGenerator

Language: **English** | [中文](#中文文档)

TwistGenerator builds periodic supercells of twisted bilayers and lattice-matched heterobilayers of two-dimensional materials for first-principles calculations. Starting from a relaxed monolayer in VASP POSCAR format, it finds commensurate moiré cells, rotates and stacks the two layers at a chosen interlayer distance, and writes the bilayer back as a POSCAR.

What it covers:

- commensurate twist angles for hexagonal, square, and rectangular lattices;
- aligned heterobilayers of two materials, with the residual lattice mismatch absorbed by one layer and reported as strain;
- an interlayer distance defined as the gap between the facing atomic planes, with the vacuum of the input slabs preserved;
- rigid in-plane sliding of the top layer to select the stacking registry;
- space-group analysis of input and output structures through spglib.

## Installation

TwistGenerator requires Python 3, numpy, and spglib. Install it in editable mode from the repository root:

```bash
pip install -e .
```

All modules live in the `twist_generator` package, e.g. `from twist_generator.generator import generate_hexagonal_210`.

## Quick start: twisted bilayer graphene

```python
from twist_generator.structure import atomic_structure
from twist_generator.search import search_hexagonal_210
from twist_generator.generator import generate_hexagonal_210

graphene = atomic_structure("POSCAR")            # relaxed monolayer, c axis along z
rows = search_hexagonal_210(Mcut=12, lattice=graphene)
```

The search prints one commensurate cell per line, as `m  n  twist angle (deg)  atoms in the bilayer`. An excerpt for graphene (2 atoms per primitive cell):

```text
7	3	9.430	148
7	4	9.430	148
9	4	7.341	244
11	5	6.009	364
```

Build the 9.43° bilayer with a 3.35 Å interlayer distance:

```python
bilayer = generate_hexagonal_210(7, 3, graphene, d=3.35,
                                 filename="tBLG_9.43.vasp", symcheck=True)
```

```text
The rotation angle is 9.430 deg
Output symmetry: SG 177 P622, Hall 471 P 6 2, point group 622, operations 12 (symprec=1e-05, angle_tolerance=-1)
```

The returned `bilayer` holds 148 atoms in a hexagonal cell with $`a = 14.96`$ Å. Its space group P622 (point group $`D_6`$) follows from the construction: both layers start from AA stacking and rotate about the origin of the input cell, which in this POSCAR is the centre of a carbon hexagon. A commensurate bilayer twisted from AA stacking about a hexagon centre has point group $`D_6`$, and one twisted about a vertical C-C bond has $`D_3`$ [1]. The twist removes all mirror planes of the monolayer (P6/mmm). See [Rotation centre](#rotation-centre) for how the input origin selects between the two.

## Commensurate twist families

Each layer is expanded by an integer supercell matrix. The two supercells have identical shape, so they share one periodic cell, and the twist angle $`\theta`$ is the rotation that maps one onto the other. In the table, $`\mathbf{a}`$ and $`\mathbf{b}`$ are the primitive lattice vectors with lengths $`a`$ and $`b`$, $`\gamma`$ is the angle between them, $`N`$ is the number of atoms in the primitive cell, and the layer columns give the first supercell vector of each layer.

| Family | Lattice | Layer 1 | Layer 2 | Twist angle | Atoms in bilayer |
| --- | --- | --- | --- | --- | --- |
| `hexagonal_210` | $`a = b,\ \gamma = 120^\circ`$ | $`m\mathbf{a} + n\mathbf{b}`$ | $`m\mathbf{a} + (m-n)\mathbf{b}`$ | $`\cos\theta = \dfrac{m^2 + 2mn - 2n^2}{2(m^2 - mn + n^2)}`$ | $`2(m^2 - mn + n^2)N`$ |
| `square_100` | $`a = b,\ \gamma = 90^\circ`$ | $`m\mathbf{a} + n\mathbf{b}`$ | $`m\mathbf{a} - n\mathbf{b}`$ | $`\theta = 2\arctan\dfrac{n}{m}`$ | $`2(m^2 + n^2)N`$ |
| `square_110` | $`a = b,\ \gamma = 90^\circ`$ | $`m\mathbf{a} + n\mathbf{b}`$ | $`n\mathbf{a} + m\mathbf{b}`$ | $`\theta = 90^\circ - 2\arctan\dfrac{n}{m}`$ | $`2(m^2 + n^2)N`$ |
| `rectangular_100` | $`\mathbf{a} \perp \mathbf{b}`$ | $`m\mathbf{a} + n\mathbf{b}`$ | $`m\mathbf{a} - n\mathbf{b}`$ | $`\theta = 2\arctan\dfrac{nb}{ma}`$ | $`2(mq + np)N`$ |

Every family has a `search_*` function that lists candidates and a `generate_*` function that builds and writes the chosen one. Both check the lattice type of the input and raise `ValueError` for a cell of another type, for example a hexagonal cell given with $`\gamma = 60^\circ`$. The two in-plane lengths may differ by up to 1% and $`\gamma`$ may deviate by up to 1°. Such small distortions are kept and reported as strain.

### Hexagonal lattices

`search_hexagonal_210(Mcut, lattice)` scans $`m`$ from 1 to `Mcut` and $`-m < n < 2m`$, and lists every coprime pair. The pair $`m = 2n`$ gives zero twist and is skipped. The table is not reduced by symmetry. $`(m, n)`$ and $`(m, m-n)`$ give mirror-image bilayers: the two layers are exchanged, so the twist has the opposite sense, while the angle and the atom count are the same. A row at $`\theta + 60^\circ`$ can reproduce the structure at $`\theta`$ in a larger cell: for graphene twisted about a hexagon centre, $`(4, -1)`$ at 81.787° gives the same P622 bilayer as $`(3, 1)`$ at 21.787°, with 84 instead of 28 atoms. With a carbon atom as rotation centre, the same two rows give different structures (P622 and P321). For a threefold layer such as h-BN they also give two distinct structures (P321 and P312). Run with `symcheck=True` to see which structure a row produces.

### Square lattices

A square lattice has two twist families, around the [100] and [110] directions, built by `generate_square_100` and `generate_square_110`. When $`m`$ and $`n`$ are both odd, the supercell is twice the primitive moiré cell, and the same angle appears in the other family as $`\left(\tfrac{m+n}{2}, \tfrac{m-n}{2}\right)`$ with half the atoms. `search_square_100` and `search_square_110` therefore skip odd-odd pairs; pass `primitive_only=False` to list them as well.

### Rectangular lattices

For a rectangular lattice ($`\mathbf{a} \perp \mathbf{b}`$, $`a \neq b`$, as in black phosphorus) the two layers are mirror images about the [100] axis. Four integers $`(m, n, p, q)`$ define the supercell vectors of layer 1 and layer 2:

```math
\begin{aligned}
\mathbf{a}_1' &= m\mathbf{a} + n\mathbf{b}, & \mathbf{b}_1' &= -p\mathbf{a} + q\mathbf{b} \\
\mathbf{a}_2' &= m\mathbf{a} - n\mathbf{b}, & \mathbf{b}_2' &= p\mathbf{a} + q\mathbf{b}
\end{aligned}
```

Both supercells have the same edge lengths. They are exactly commensurate when $`\mathbf{a}_1' \perp \mathbf{b}_1'`$, that is $`p/q = nb^2/(ma^2)`$, which requires $`b^2/a^2`$ to be rational. Otherwise a small shear remains, and the bilayer absorbs it as strain in the top layer (see [Lattice mismatch and strain](#lattice-mismatch-and-strain)). On a square lattice, $`p = n`$ and $`q = m`$ reproduce `generate_square_100(m, n)` exactly.

`search_rectangular_100(Mcut, lattice, strain_tol=0.01)` keeps, for each coprime $`(m, n)`$, the smallest $`q`$ (up to `Qcut`, default `4*Mcut`) whose largest principal strain is below `strain_tol`. Columns: `m  n  p  q  twist angle (deg)  atoms  strain (%)`. For a 3.30 Å × 4.62 Å cell with one atom and `Mcut=3`:

```text
1	1	2	1	109.470	6	0.957%
1	2	4	1	141.056	18	0.637%
1	3	6	1	153.473	38	0.452%
2	1	1	1	70.530	6	0.957%
2	3	3	1	129.520	22	0.782%
3	1	2	3	50.480	22	0.782%
3	2	9	7	85.588	78	0.809%
```

```python
from twist_generator.search import search_rectangular_100
from twist_generator.generator import generate_rectangular_100

rect = atomic_structure("POSCAR_rect")
rows = search_rectangular_100(Mcut=3, lattice=rect)
generate_rectangular_100(2, 1, 1, 1, rect, d=3.5, filename="rect_70.53.vasp")
```

```text
The rotation angle is 70.530 deg
0.9569% / -0.9478% principal strain was applied on layer B to match layer A
```

The search returns the strain as a fraction; the printed table shows it in percent.

## Aligned heterobilayers

For two materials with the same lattice type and parallel axes, `search_aligned` stacks an $`m \times m`$ supercell of material A on an $`n \times n`$ supercell of material B and reports the length mismatch $`(nb - ma)/(ma)`$, where $`a`$ and $`b`$ are the lattice constants of A and B:

```python
from twist_generator.search import search_aligned
from twist_generator.generator import generate_aligned

hbn = atomic_structure("POSCAR_hBN")
rows = search_aligned(Mcut=60, latticeA=graphene, latticeB=hbn, strain_tol=0.002)
```

For graphene ($`a = 2.460`$ Å) on h-BN ($`a = 2.504`$ Å), the rows around the best match are:

```text
56	55	137.760	-0.029%
57	56	140.220	0.003%
58	57	142.680	0.034%
```

Columns: `m  n  supercell length (Å)  mismatch (%)`. The $`57 \times 57`$ graphene on $`56 \times 56`$ h-BN cell matches to 0.003% and holds 12 770 atoms:

```python
bilayer = generate_aligned(graphene, hbn, 57, 56, d=3.3, filename="G_hBN.vasp")
```

## Stacking geometry

### Interlayer distance and vacuum

The interlayer distance `d` (in Å) is the gap between the topmost atomic plane of layer A and the bottommost atomic plane of layer B. It is neither the lattice constant $`c`$ nor the distance between layer centres. The thickness $`t`$ and vacuum $`v`$ of each slab are taken from the largest gap between atoms along the c axis, so slabs wrapped across the cell boundary are handled correctly. The bilayer has

```math
c = t_A + d + t_B + v, \qquad v = \max(v_A, v_B)
```

Passing `vacuum=...` sets $`v`$ directly. In the quick-start example, a flat graphene sheet in a 20 Å cell gives $`c = 0 + 3.35 + 0 + 20 = 23.35`$ Å. The generators default to `d=4`; set it to the equilibrium spacing of your system.

### Rotation centre

Both layers are generated from the same AA-stacked monolayer and rotated about the origin of the input cell. The origin of the POSCAR therefore sets the rotation centre, and with it the symmetry of the commensurate bilayer [1]. For graphene and the $`(7, 3)`$ cell above:

| Origin of the input POSCAR | Point group | Space group |
| --- | --- | --- |
| centre of a carbon hexagon | $`D_6`$ | P622 |
| carbon atom | $`D_3`$ | P321 |

Shift the atomic coordinates of the input POSCAR to place the origin where you want the rotation axis; `translation` then slides the top layer relative to this reference.

### Sliding the top layer

`translation=[x, y, 0]` shifts layer B by $`x\mathbf{A}_1 + y\mathbf{A}_2`$, where $`\mathbf{A}_1`$ and $`\mathbf{A}_2`$ are the bilayer supercell vectors. Use it to select the stacking registry of an aligned bilayer, for example AA versus AB, or to move the origin of a moiré pattern:

```python
generate_aligned(graphene, hbn, 1, 1, d=3.3, translation=[1/3, 1/3, 0], filename="shifted.vasp")
```

### Lattice mismatch and strain

The two layers do not need identical in-plane cells. The bilayer adopts the in-plane cell of the reference layer, chosen by `use_axis='A'` (default) or `use_axis='B'`. The other layer keeps its fractional coordinates and is strained onto that cell, and the two principal strains applied to it are printed:

```text
-1.9608% / -1.9608% principal strain was applied on layer B to match layer A
```

If either principal strain exceeds 5%, the line starts with `WARNING: large lattice mismatch!`. The structure is still written, so check the strain before using it. Matched cells print nothing.

The reported twist angle is the rotational part of the in-plane deformation that maps the supercell of layer B onto that of layer A. For exactly commensurate cells it equals the angle between the two supercells.

## Input structures

- VASP5 POSCAR or CONTCAR with an element line, in Direct or Cartesian coordinates, with any scale factor (a negative value is read as the cell volume, as in VASP). After reading, structures are stored with scale factor 1 and Direct coordinates.
- A slab geometry: $`\mathbf{c}`$ along $`z`$, $`\mathbf{a}`$ and $`\mathbf{b}`$ in the $`xy`$ plane, and one vacuum region along $`\mathbf{c}`$. Stacking a structure without a unique vacuum gap, such as a bulk crystal, raises `ValueError`.
- Selective-dynamics flags are carried into the bilayer.
- LAMMPS data files can be read with `atomic_structure(file, mode="lammps", mass_dict={mass: element})`.

Output files are VASP5 POSCARs in Direct coordinates, with atoms grouped by element.

## Symmetry analysis

Symmetry analysis uses spglib and is off by default. Pass `symcheck=True` when reading a structure or to any generator, or query a structure directly:

```python
graphene = atomic_structure("POSCAR", symcheck=True)
# Input symmetry: SG 191 P6/mmm, Hall 485 -P 6 2, point group 6/mmm, operations 24 (symprec=1e-05, angle_tolerance=-1)

info = bilayer.get_symmetry(symprec=1e-5)
info["international"], info["pointgroup"]   # ('P622', '622') for the 9.43° bilayer above
```

`get_symmetry` returns a dictionary with the keys `found`, `number`, `international`, `hall_number`, `hall`, `pointgroup`, `n_operations`, `symprec`, and `angle_tolerance`.

## API overview

| Module | Function | Purpose |
| --- | --- | --- |
| `structure` | `atomic_structure(file, mode="vasp", symcheck=False)` | read a structure |
| | `.transform(P, p=[0, 0, 0])` | supercell from an integer matrix $`P`$ with $`\det P > 0`$ (columns are the new lattice vectors in the old basis) |
| | `.print_POSCAR(file, symcheck=False)` | write a POSCAR |
| | `.get_symmetry()`, `.print_symmetry()` | spglib analysis |
| `search` | `search_hexagonal_210(Mcut, lattice)` | hexagonal twist candidates |
| | `search_square_100`, `search_square_110(Mcut, lattice, primitive_only=True)` | square twist candidates |
| | `search_rectangular_100(Mcut, lattice, *, strain_tol=0.01, Qcut=None)` | rectangular twist candidates |
| | `search_aligned(Mcut, latticeA, latticeB, strain_tol=0.001)` | aligned heterobilayer candidates |
| `generator` | `generate_hexagonal_210(m, n, lattice, ...)` | build and write a hexagonal twisted bilayer |
| | `generate_square_100`, `generate_square_110(m, n, lattice, ...)` | square twisted bilayers |
| | `generate_rectangular_100(m, n, p, q, lattice, ...)` | rectangular twisted bilayer |
| | `generate_aligned(latticeA, latticeB, m, n, ...)` | aligned heterobilayer |
| | `generate_bilayer(P1, P2, lattice, ...)` | bilayer from explicit right-handed supercell matrices ($`\det P > 0`$) |
| `build` | `build_bilayer`, `build_bilayer_aligned` | same as the generators, without writing a file |
| `tools` | `combine_lattice(A, B, d, vacuum=None, use_axis="A")` | stack two slabs |
| | `calc_cell_mismatch(basis_ref, basis_def)` | twist angle and principal strains between two cells |

All generators accept `d`, `filename`, `vacuum`, `translation`, `use_axis`, and `symcheck`, and return the bilayer as an `atomic_structure`. Every search function prints its table and returns the rows as a list of tuples. With `writeflag=True` it also writes each candidate, to `<angle>_<m>_<n>.vasp` for twists (`<angle>_<m>_<n>_<p>_<q>.vasp` for the rectangular family) and `<m>_<n>.vasp` for aligned bilayers.

## Tests

```bash
python -m unittest discover -s tests -v
```

The test suite covers POSCAR reading, supercell construction, input validation, layer spacing and vacuum, lattice-mismatch handling, all search and generator functions, and the spglib reports. A single file runs as `python tests/test_search.py`.

## References

[1] M. Angeli, D. Mandelli, A. Valli, A. Amaricci, M. Capone, E. Tosatti, and M. Fabrizio, Emergent $`D_6`$ symmetry in fully-relaxed magic-angle twisted bilayer graphene, Phys. Rev. B 98, 235137 (2018).

---

<a id="中文文档"></a>

[English](#twistgenerator) | **中文**

# TwistGenerator

TwistGenerator 为第一性原理计算构建二维材料转角双层和晶格匹配异质双层的周期性超胞。它从 VASP POSCAR 格式的弛豫单层结构出发，寻找公度的 moiré 超胞，把两层按指定层间距旋转、堆叠，再以 POSCAR 格式写出双层结构。

主要功能：

- 六角、方形和矩形晶格的公度转角；
- 两种材料的对齐异质双层，剩余晶格失配由其中一层吸收，并以应变形式报告；
- 层间距定义为相对两个原子面之间的间隙，并保留输入 slab 的真空层；
- 上层的面内刚性平移，用于选择堆垛方式；
- 通过 spglib 分析输入和输出结构的空间群。

## 安装

需要 Python 3、numpy 和 spglib。在仓库根目录以 editable 模式安装：

```bash
pip install -e .
```

所有模块都在 `twist_generator` 包中，例如 `from twist_generator.generator import generate_hexagonal_210`。

## 快速上手：转角双层石墨烯

```python
from twist_generator.structure import atomic_structure
from twist_generator.search import search_hexagonal_210
from twist_generator.generator import generate_hexagonal_210

graphene = atomic_structure("POSCAR")            # 弛豫后的单层，c 轴沿 z
rows = search_hexagonal_210(Mcut=12, lattice=graphene)
```

搜索结果每行对应一个公度超胞，依次为 `m  n  转角 (deg)  双层原子数`。石墨烯（原胞 2 个原子）的部分输出：

```text
7	3	9.430	148
7	4	9.430	148
9	4	7.341	244
11	5	6.009	364
```

构建层间距 3.35 Å 的 9.43° 双层：

```python
bilayer = generate_hexagonal_210(7, 3, graphene, d=3.35,
                                 filename="tBLG_9.43.vasp", symcheck=True)
```

```text
The rotation angle is 9.430 deg
Output symmetry: SG 177 P622, Hall 471 P 6 2, point group 622, operations 12 (symprec=1e-05, angle_tolerance=-1)
```

返回的 `bilayer` 含 148 个原子，六角晶胞 $`a = 14.96`$ Å。它的空间群 P622（点群 $`D_6`$）由构造方式决定：两层都从 AA 堆垛出发，绕输入晶胞的原点旋转，而这个 POSCAR 的原点位于碳六元环的中心。由 AA 堆垛绕六元环中心旋转得到的公度双层点群为 $`D_6`$，绕竖直 C-C 键旋转则为 $`D_3`$ [1]。转角破坏了单层（P6/mmm）的全部镜面。输入原点如何决定这两种情形，见[旋转中心](#旋转中心)。

## 公度转角族

每一层都用一个整数超胞矩阵扩胞。两层超胞形状相同，因而共享同一个周期性晶胞，转角 $`\theta`$ 就是把一个超胞转到另一个超胞上的旋转角。表中 $`\mathbf{a}`$、$`\mathbf{b}`$ 为原胞基矢，$`a`$、$`b`$ 为其长度，$`\gamma`$ 为二者夹角，$`N`$ 为原胞原子数，两层各自一栏给出该层超胞的第一个基矢。

| 族 | 晶格 | 第 1 层 | 第 2 层 | 转角 | 双层原子数 |
| --- | --- | --- | --- | --- | --- |
| `hexagonal_210` | $`a = b,\ \gamma = 120^\circ`$ | $`m\mathbf{a} + n\mathbf{b}`$ | $`m\mathbf{a} + (m-n)\mathbf{b}`$ | $`\cos\theta = \dfrac{m^2 + 2mn - 2n^2}{2(m^2 - mn + n^2)}`$ | $`2(m^2 - mn + n^2)N`$ |
| `square_100` | $`a = b,\ \gamma = 90^\circ`$ | $`m\mathbf{a} + n\mathbf{b}`$ | $`m\mathbf{a} - n\mathbf{b}`$ | $`\theta = 2\arctan\dfrac{n}{m}`$ | $`2(m^2 + n^2)N`$ |
| `square_110` | $`a = b,\ \gamma = 90^\circ`$ | $`m\mathbf{a} + n\mathbf{b}`$ | $`n\mathbf{a} + m\mathbf{b}`$ | $`\theta = 90^\circ - 2\arctan\dfrac{n}{m}`$ | $`2(m^2 + n^2)N`$ |
| `rectangular_100` | $`\mathbf{a} \perp \mathbf{b}`$ | $`m\mathbf{a} + n\mathbf{b}`$ | $`m\mathbf{a} - n\mathbf{b}`$ | $`\theta = 2\arctan\dfrac{nb}{ma}`$ | $`2(mq + np)N`$ |

每一族都有一个列出候选的 `search_*` 函数，和一个构建并写出选定结构的 `generate_*` 函数。两者都会检查输入的晶格类型，类型不符时抛出 `ValueError`，例如以 $`\gamma = 60^\circ`$ 给出的六角晶胞。两个面内晶格常数允许相差 1% 以内，$`\gamma`$ 允许偏离 1° 以内，这类小畸变会被保留，并以应变形式报告。

### 六角晶格

`search_hexagonal_210(Mcut, lattice)` 让 $`m`$ 从 1 取到 `Mcut`，在 $`-m < n < 2m`$ 范围内列出所有互质的 $`(m, n)`$。$`m = 2n`$ 对应零转角，予以跳过。表格没有按对称性约化。$`(m, n)`$ 与 $`(m, m-n)`$ 给出互为镜像的两个双层：上下两层互换，转角方向相反，而转角大小和原子数相同。$`\theta + 60^\circ`$ 的一行可能以更大的晶胞重现 $`\theta`$ 的结构：石墨烯绕六元环中心旋转时，81.787° 的 $`(4, -1)`$ 与 21.787° 的 $`(3, 1)`$ 给出同一个 P622 双层，原子数为 84 而不是 28。以碳原子为旋转中心时，这两行给出不同的结构（P622 与 P321）。对 h-BN 这类三重对称的单层，它们同样是两个不同的结构（P321 与 P312）。用 `symcheck=True` 运行即可看到某一行对应哪种结构。

### 方形晶格

方形晶格有两族转角，分别绕 [100] 和 [110] 方向，由 `generate_square_100` 和 `generate_square_110` 构建。$`m`$、$`n`$ 同为奇数时，超胞是 moiré 原胞的 2 倍，同一转角会在另一族中以 $`\left(\tfrac{m+n}{2}, \tfrac{m-n}{2}\right)`$ 出现，原子数减半。因此 `search_square_100` 和 `search_square_110` 默认跳过奇-奇组合，传入 `primitive_only=False` 可一并列出。

### 矩形晶格

对矩形晶格（$`\mathbf{a} \perp \mathbf{b}`$，$`a \neq b`$，如黑磷），两层关于 [100] 轴互为镜像。四个整数 $`(m, n, p, q)`$ 确定第 1 层和第 2 层的超胞基矢：

```math
\begin{aligned}
\mathbf{a}_1' &= m\mathbf{a} + n\mathbf{b}, & \mathbf{b}_1' &= -p\mathbf{a} + q\mathbf{b} \\
\mathbf{a}_2' &= m\mathbf{a} - n\mathbf{b}, & \mathbf{b}_2' &= p\mathbf{a} + q\mathbf{b}
\end{aligned}
```

两层超胞的边长相同。当 $`\mathbf{a}_1' \perp \mathbf{b}_1'`$，即 $`p/q = nb^2/(ma^2)`$ 时严格公度，这要求 $`b^2/a^2`$ 为有理数。否则会剩下小的剪切，由上层以应变形式吸收（见[晶格失配与应变](#晶格失配与应变)）。在方形晶格上取 $`p = n`$、$`q = m`$，结果与 `generate_square_100(m, n)` 完全相同。

`search_rectangular_100(Mcut, lattice, strain_tol=0.01)` 对每组互质的 $`(m, n)`$，保留最大主应变低于 `strain_tol` 的最小 $`q`$（上限 `Qcut`，默认 `4*Mcut`）。各列为 `m  n  p  q  转角 (deg)  原子数  应变 (%)`。单原子 3.30 Å × 4.62 Å 晶胞、`Mcut=3` 时：

```text
1	1	2	1	109.470	6	0.957%
1	2	4	1	141.056	18	0.637%
1	3	6	1	153.473	38	0.452%
2	1	1	1	70.530	6	0.957%
2	3	3	1	129.520	22	0.782%
3	1	2	3	50.480	22	0.782%
3	2	9	7	85.588	78	0.809%
```

```python
from twist_generator.search import search_rectangular_100
from twist_generator.generator import generate_rectangular_100

rect = atomic_structure("POSCAR_rect")
rows = search_rectangular_100(Mcut=3, lattice=rect)
generate_rectangular_100(2, 1, 1, 1, rect, d=3.5, filename="rect_70.53.vasp")
```

```text
The rotation angle is 70.530 deg
0.9569% / -0.9478% principal strain was applied on layer B to match layer A
```

搜索函数返回的应变是小数，打印的表格中是百分数。

## 对齐异质双层

对晶格类型相同、晶轴平行的两种材料，`search_aligned` 把材料 A 的 $`m \times m`$ 超胞叠在材料 B 的 $`n \times n`$ 超胞上，并报告长度失配 $`(nb - ma)/(ma)`$，其中 $`a`$、$`b`$ 分别是 A、B 的晶格常数：

```python
from twist_generator.search import search_aligned
from twist_generator.generator import generate_aligned

hbn = atomic_structure("POSCAR_hBN")
rows = search_aligned(Mcut=60, latticeA=graphene, latticeB=hbn, strain_tol=0.002)
```

石墨烯（$`a = 2.460`$ Å）叠在 h-BN（$`a = 2.504`$ Å）上时，最佳匹配附近的几行为：

```text
56	55	137.760	-0.029%
57	56	140.220	0.003%
58	57	142.680	0.034%
```

各列为 `m  n  超胞边长 (Å)  失配 (%)`。$`57 \times 57`$ 石墨烯叠在 $`56 \times 56`$ h-BN 上的超胞失配为 0.003%，含 12 770 个原子：

```python
bilayer = generate_aligned(graphene, hbn, 57, 56, d=3.3, filename="G_hBN.vasp")
```

## 堆垛几何

### 层间距与真空层

层间距 `d`（单位 Å）是 A 层最上原子面与 B 层最下原子面之间的间隙，既不是晶格常数 $`c`$，也不是两层中心之间的距离。每个 slab 的厚度 $`t`$ 和真空层 $`v`$ 由沿 c 轴方向原子间的最大间隙确定，因此跨越晶胞边界的 slab 也能正确处理。双层满足：

```math
c = t_A + d + t_B + v, \qquad v = \max(v_A, v_B)
```

传入 `vacuum=...` 可直接指定 $`v`$。快速上手的例子中，平面石墨烯放在 20 Å 的晶胞里，得到 $`c = 0 + 3.35 + 0 + 20 = 23.35`$ Å。各 generator 的默认值是 `d=4`，请设为所研究体系的平衡层间距。

### 旋转中心

两层都由同一个 AA 堆垛的单层生成，并绕输入晶胞的原点旋转。因此 POSCAR 的原点就是旋转中心，并决定公度双层的对称性 [1]。以石墨烯和上文的 $`(7, 3)`$ 超胞为例：

| 输入 POSCAR 的原点 | 点群 | 空间群 |
| --- | --- | --- |
| 碳六元环中心 | $`D_6`$ | P622 |
| 碳原子 | $`D_3`$ | P321 |

平移输入 POSCAR 中的原子坐标，即可把原点放在希望的旋转轴上；`translation` 再在此基础上平移上层。

### 上层平移

`translation=[x, y, 0]` 把 B 层平移 $`x\mathbf{A}_1 + y\mathbf{A}_2`$，其中 $`\mathbf{A}_1`$、$`\mathbf{A}_2`$ 为双层超胞基矢。它可用于选择对齐双层的堆垛方式（例如 AA 与 AB），或移动 moiré 图样的原点：

```python
generate_aligned(graphene, hbn, 1, 1, d=3.3, translation=[1/3, 1/3, 0], filename="shifted.vasp")
```

### 晶格失配与应变

两层的面内晶胞不必完全相同。双层采用参考层的面内晶胞，参考层由 `use_axis='A'`（默认）或 `use_axis='B'` 指定。另一层保持分数坐标不变，被应变到该晶胞上，程序会打印施加在这一层上的两个主应变：

```text
-1.9608% / -1.9608% principal strain was applied on layer B to match layer A
```

任一主应变超过 5% 时，这一行以 `WARNING: large lattice mismatch!` 开头。结构仍会照常写出，使用前请检查应变大小。晶胞一致时不打印任何内容。

报告的转角是把 B 层超胞映射到 A 层超胞的面内形变中的旋转部分。对严格公度的超胞，它等于两个超胞之间的夹角。

## 输入结构

- 含元素行的 VASP5 POSCAR 或 CONTCAR，Direct 或 Cartesian 坐标均可，缩放因子任意（与 VASP 一致，负值表示晶胞体积）。读入后结构统一以缩放因子 1 和 Direct 坐标保存。
- slab 几何：$`\mathbf{c}`$ 沿 $`z`$ 方向，$`\mathbf{a}`$、$`\mathbf{b}`$ 在 $`xy`$ 平面内，沿 $`\mathbf{c}`$ 只有一个真空区。堆叠没有唯一真空间隙的结构（如体相晶体）时会抛出 `ValueError`。
- Selective dynamics 标记会保留到双层结构中。
- LAMMPS data 文件可以用 `atomic_structure(file, mode="lammps", mass_dict={mass: element})` 读入。

输出文件为 Direct 坐标的 VASP5 POSCAR，原子按元素分组。

## 对称性分析

对称性分析基于 spglib，默认关闭。读入结构或调用任一 generator 时传入 `symcheck=True` 即可开启，也可以直接查询结构：

```python
graphene = atomic_structure("POSCAR", symcheck=True)
# Input symmetry: SG 191 P6/mmm, Hall 485 -P 6 2, point group 6/mmm, operations 24 (symprec=1e-05, angle_tolerance=-1)

info = bilayer.get_symmetry(symprec=1e-5)
info["international"], info["pointgroup"]   # 上文 9.43° 双层为 ('P622', '622')
```

`get_symmetry` 返回的字典包含 `found`、`number`、`international`、`hall_number`、`hall`、`pointgroup`、`n_operations`、`symprec` 和 `angle_tolerance`。

## API 一览

| 模块 | 函数 | 用途 |
| --- | --- | --- |
| `structure` | `atomic_structure(file, mode="vasp", symcheck=False)` | 读入结构 |
| | `.transform(P, p=[0, 0, 0])` | 按 $`\det P > 0`$ 的整数矩阵 $`P`$ 扩胞（各列是新基矢在旧基矢下的分量） |
| | `.print_POSCAR(file, symcheck=False)` | 写出 POSCAR |
| | `.get_symmetry()`、`.print_symmetry()` | spglib 对称性分析 |
| `search` | `search_hexagonal_210(Mcut, lattice)` | 六角转角候选 |
| | `search_square_100`、`search_square_110(Mcut, lattice, primitive_only=True)` | 方形转角候选 |
| | `search_rectangular_100(Mcut, lattice, *, strain_tol=0.01, Qcut=None)` | 矩形转角候选 |
| | `search_aligned(Mcut, latticeA, latticeB, strain_tol=0.001)` | 对齐异质双层候选 |
| `generator` | `generate_hexagonal_210(m, n, lattice, ...)` | 构建并写出六角转角双层 |
| | `generate_square_100`、`generate_square_110(m, n, lattice, ...)` | 方形转角双层 |
| | `generate_rectangular_100(m, n, p, q, lattice, ...)` | 矩形转角双层 |
| | `generate_aligned(latticeA, latticeB, m, n, ...)` | 对齐异质双层 |
| | `generate_bilayer(P1, P2, lattice, ...)` | 由给定的右手系超胞矩阵（$`\det P > 0`$）构建双层 |
| `build` | `build_bilayer`、`build_bilayer_aligned` | 与 generator 相同，但不写文件 |
| `tools` | `combine_lattice(A, B, d, vacuum=None, use_axis="A")` | 堆叠两个 slab |
| | `calc_cell_mismatch(basis_ref, basis_def)` | 两个晶胞之间的转角和主应变 |

所有 generator 都接受 `d`、`filename`、`vacuum`、`translation`、`use_axis` 和 `symcheck`，并以 `atomic_structure` 返回双层结构。每个搜索函数都打印表格，并以元组列表返回各行。`writeflag=True` 时还会写出每个候选，转角双层写到 `<angle>_<m>_<n>.vasp`（矩形族为 `<angle>_<m>_<n>_<p>_<q>.vasp`），对齐双层写到 `<m>_<n>.vasp`。

## 测试

```bash
python -m unittest discover -s tests -v
```

测试覆盖 POSCAR 读入、超胞构建、输入校验、层间距与真空层、晶格失配处理、全部搜索和 generator 函数，以及 spglib 报告。单个文件可以用 `python tests/test_search.py` 运行。

## 参考文献

[1] M. Angeli, D. Mandelli, A. Valli, A. Amaricci, M. Capone, E. Tosatti, and M. Fabrizio, Emergent $`D_6`$ symmetry in fully-relaxed magic-angle twisted bilayer graphene, Phys. Rev. B 98, 235137 (2018).
