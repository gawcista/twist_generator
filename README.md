# TwistGenerator

Language: **English** | [中文](#中文文档)

TwistGenerator is a small Python toolkit for building twisted bilayer and aligned bilayer slab structures from VASP-style POSCAR/CONTCAR inputs. The default documentation is shown in English; the Chinese version is available at the bottom of this page.

## Core Distance Convention

The bilayer spacing parameter `d` is the target Cartesian distance, in Angstrom, between the closest inner surfaces of the two atomic slabs.

The final c-axis length is built from the physical slab thicknesses, the target interlayer gap, and the external vacuum already present in the input structures:

```text
vacuum_A = c_A - thickness_A
vacuum_B = c_B - thickness_B
vacuum_final = max(vacuum_A, vacuum_B)

c_final = thickness_A + d + thickness_B + vacuum_final
```

This means:

- `d` is not the final c-axis length.
- `d` is not the center-to-center distance between layers.
- By default, the final external vacuum is the larger external vacuum from the two input slabs.
- Pass `vacuum=<number>` to override the final external vacuum explicitly.

The code identifies the slab thickness with the largest periodic z-gap method. This is more robust for slab structures whose atoms are wrapped across the fractional z boundary.

## Installation

Install the package in editable mode from the repository root, so that source edits take effect immediately:

```bash
pip install -e .
```

The modules live in the `twist_generator/` package directory and are imported as `twist_generator.<module>`, e.g. `from twist_generator.generator import generate_hexagonal_210`.

## Basic Setup

Load a single-layer POSCAR:

```python
from twist_generator.structure import atomic_structure

lattice = atomic_structure("POSCAR")
```

The reader accepts Direct and Cartesian coordinates and any scale factor on line 2 (a negative value is read as the target cell volume, as in VASP). After reading, the structure is always stored with scale factor `1.0` and Direct coordinates, so every later step works with real lattice vectors. The file must be in VASP5 format, with an element-symbol line; a VASP4 file raises `ValueError`.

Reading a structure does not run symmetry checks by default. Enable spglib symmetry reporting when needed:

```python
lattice = atomic_structure("POSCAR", symcheck=True)
```

This prints a one-line summary such as:

```text
Input symmetry: SG 191 P6/mmm, Hall 480 -P 6 2, point group 6/mmm, operations 24 (symprec=1e-05, angle_tolerance=-1)
```

## Symmetry Analysis

Symmetry analysis is implemented with `spglib`. You can query or print symmetry from any `atomic_structure` object:

```python
info = lattice.get_symmetry(symprec=1e-5, angle_tolerance=-1.0)
lattice.print_symmetry(label="Monolayer symmetry")
```

The returned `info` dictionary includes:

```python
{
    "found": True,
    "number": 191,
    "international": "P6/mmm",
    "hall_number": 480,
    "hall": "-P 6 2",
    "pointgroup": "6/mmm",
    "n_operations": 24,
}
```

`print_POSCAR()` does not run symmetry checks by default. Enable when needed:

```python
bilayer.print_POSCAR("CONTCAR", symcheck=True)
```

## `generator` Module

Use `twist_generator.generator` when you want ready-made structure-generation helpers that write output files directly. Every `generate_*` helper also returns the bilayer as an `atomic_structure`.

### Hexagonal 210 Twist

```python
from twist_generator.structure import atomic_structure
from twist_generator.generator import generate_hexagonal_210

lattice = atomic_structure("POSCAR")

generate_hexagonal_210(
    m=7,
    n=3,
    lattice=lattice,
    d=3.35,
    filename="twisted_hex_210.vasp",
)
```

### Square Twists

```python
from twist_generator.generator import generate_square_100, generate_square_110

generate_square_100(
    m=5,
    n=2,
    lattice=lattice,
    d=3.35,
    filename="twisted_square_100.vasp",
)

generate_square_110(
    m=5,
    n=2,
    lattice=lattice,
    d=3.35,
    filename="twisted_square_110.vasp",
)
```

### Rectangular 100 Twist

For a rectangular lattice (a ⟂ b, |a| ≠ |b|) the two layers are mirror images about the [100] axis. Four integers `(m, n, p, q)` define the supercell vectors:

```text
layer 1:  a1' = m*a + n*b    b1' = -p*a + q*b
layer 2:  a2' = m*a - n*b    b2' = p*a + q*b
```

Both supercells have identical edge lengths. They match exactly when `a1'` is perpendicular to `b1'`, i.e. `p/q = n*b^2 / (m*a^2)`, which requires `b^2/a^2` to be rational. Otherwise the remaining shear is absorbed by straining layer B onto layer A (see "Lattice mismatch" below), and the printed strain tells you how large it is. Use `search_rectangular_100` to pick `(m, n, p, q)`. With `p = n` and `q = m` on a square lattice, the result is identical to `generate_square_100(m, n)`.

```python
from twist_generator.generator import generate_rectangular_100

generate_rectangular_100(
    m=2,
    n=1,
    p=1,
    q=1,
    lattice=lattice,
    d=3.5,
    filename="rect_100_2_1_1_1.vasp",
)
```

### Aligned Heterobilayer

```python
from twist_generator.structure import atomic_structure
from twist_generator.generator import generate_aligned

lattice_a = atomic_structure("POSCAR_A")
lattice_b = atomic_structure("POSCAR_B")

generate_aligned(
    latticeA=lattice_a,
    latticeB=lattice_b,
    m=4,
    n=5,
    d=3.35,
    vacuum=18.0,
    translation=[0.0, 0.0, 0.0],
    filename="aligned_4_5.vasp",
)
```

Available helpers:

```python
generate_bilayer(P1, P2, lattice, d=4, filename='CONTCAR', vacuum=None, symcheck=False, symprec=1e-5, angle_tolerance=-1.0, **kargs)
generate_square_100(m, n, **kargs)
generate_square_110(m, n, **kargs)
generate_hexagonal_210(m, n, **kargs)
generate_rectangular_100(m, n, p, q, lattice, **kargs)
generate_aligned(latticeA, latticeB, m, n, d=4, filename='CONTCAR', vacuum=None, symcheck=False, symprec=1e-5, angle_tolerance=-1.0, **kargs)
```

The `generator` helpers do not run symmetry checks by default. Pass `symcheck=True` to enable output symmetry reporting.

## `build` Module

Use `twist_generator.build` when you want the generated structure object back instead of writing a file immediately.

### Twisted Bilayer From Explicit Matrices

```python
from twist_generator.build import build_bilayer

P1 = [[7, -3, 0], [3, 4, 0], [0, 0, 1]]
P2 = [[7, -4, 0], [4, 3, 0], [0, 0, 1]]

bilayer = build_bilayer(
    P1=P1,
    P2=P2,
    d=3.35,
    lattice=lattice,
    use_axis='A',
    translation=[0.0, 0.0, 0.0],
    vacuum=None,
)

bilayer.print_POSCAR("CONTCAR")
```

`use_axis='A'` keeps layer A's in-plane basis and strains/rebases layer B onto it. `use_axis='B'` does the opposite.

The printed rotation angle is the rotation part of the in-plane deformation that maps layer B's supercell onto layer A's. For an exactly commensurate twist this equals the angle between the two `a` vectors; for the rectangular 100 family it equals `2*atan(n*b / (m*a))`.

### Lattice Mismatch

The two layers do not need identical in-plane cells. `combine_lattice` (and therefore every builder and generator) keeps the in-plane cell of the `use_axis` layer and strains the other layer onto it, keeping that layer's fractional coordinates. When the cells differ, it prints the two principal strains applied to the strained layer:

```text
-1.9608% / -1.9608% principal strain was applied on layer B to match layer A
```

If either principal strain exceeds 5%, the line starts with `WARNING: large lattice mismatch! ` and the structure is still built. Matched cells print nothing. `use_axis` must be `'A'` or `'B'`; any other value raises `ValueError`.

### Aligned Bilayer From Two Materials

```python
from twist_generator.build import build_bilayer_aligned

bilayer = build_bilayer_aligned(
    P1=[[4, 0, 0], [0, 4, 0], [0, 0, 1]],
    P2=[[5, 0, 0], [0, 5, 0], [0, 0, 1]],
    d=3.35,
    lattA=lattice_a,
    lattB=lattice_b,
    use_axis='A',
    translation=[0.25, 0.0, 0.0],
    vacuum=18.0,
)

bilayer.print_POSCAR("aligned.vasp")
```

Available builders:

```python
build_bilayer(P1, P2, d, lattice, use_axis='A', translation=[0., 0., 0.], vacuum=None)
build_bilayer_aligned(P1, P2, d, lattA, lattB, use_axis='A', translation=[0., 0., 0.], vacuum=None)
build_trilayer_ABC_hex(P1, P2, P3, d, lattA, lattB, lattC, autocorrection=True)
```

`build_trilayer_ABC_hex` is present for legacy trilayer workflows. The current spacing tests focus on bilayers.

## `search` Module

Use `twist_generator.search` to list candidate commensurate cells before generating a structure. Each search function prints tab-separated rows and returns the same rows as a list of tuples. For hexagonal and square twist searches, the columns are:

```text
m    n    angle(deg)    atom_count
```

`atom_count` is the total number of atoms in the bilayer. For rectangular 100 searches, the columns are:

```text
m    n    p    q    angle(deg)    atom_count    strain_percent
```

The returned rows hold the strain as a fraction (`0.00957`), while the printed table shows percent. For aligned searches, the columns are:

```text
m    n    supercell_length    strain_percent
```

With `writeflag=True`, twist searches write each candidate to `'<angle>_<atom_count>.vasp'` (angle with three decimals) and aligned searches write `'<m>_<n>.vasp'`.

### Search Hexagonal Candidates

```python
from twist_generator.structure import atomic_structure
from twist_generator.search import search_hexagonal_210

lattice = atomic_structure("POSCAR")

search_hexagonal_210(
    Mcut=20,
    lattice=lattice,
    writeflag=False,
)
```

After choosing a printed `(m, n)` pair, generate the file with `generator`:

```python
from twist_generator.generator import generate_hexagonal_210

generate_hexagonal_210(
    m=13,
    n=6,
    lattice=lattice,
    d=3.35,
    filename="hex_13_6.vasp",
)
```

### Search Square Candidates

A square lattice has two twist families, around the [100] and [110] directions, matching `generate_square_100` and `generate_square_110`.

```python
from twist_generator.search import search_square_100, search_square_110

search_square_100(Mcut=20, lattice=lattice, writeflag=False)
search_square_110(Mcut=20, lattice=lattice, writeflag=False)
```

When `m` and `n` are both odd, the supercell is twice the primitive moiré cell, and the same angle appears in the other family as `((m+n)/2, (m-n)/2)` with half the atoms. Both searches skip these pairs by default; pass `primitive_only=False` to list them.

### Search Rectangular 100 Candidates

```python
from twist_generator.search import search_rectangular_100

rows = search_rectangular_100(Mcut=3, lattice=lattice, strain_tol=0.01)
```

For a 3.30 Å × 4.62 Å cell with one atom, this prints:

```text
1	1	2	1	109.470	6	0.957%
1	2	4	1	141.056	18	0.637%
1	3	6	1	153.473	38	0.452%
2	1	1	1	70.530	6	0.957%
2	3	3	1	129.520	22	0.782%
3	1	2	3	50.480	22	0.782%
3	2	9	7	85.588	78	0.809%
```

For each coprime `(m, n)` the search keeps the smallest `q` (up to `Qcut`, default `4*Mcut`) whose largest principal strain is below `strain_tol`. The lattice must have γ = 90°, otherwise `ValueError` is raised. Feed a chosen row into the generator:

```python
generate_rectangular_100(m=2, n=1, p=1, q=1, lattice=lattice, d=3.5, filename="rect.vasp")
```

which prints:

```text
The rotation angle is 70.530 deg
0.9569% / -0.9478% principal strain was applied on layer B to match layer A
```

### Search Aligned Heterobilayers

```python
from twist_generator.search import search_aligned

search_aligned(
    Mcut=30,
    latticeA=lattice_a,
    latticeB=lattice_b,
    strain_tol=0.001,
    writeflag=False,
)
```

For the most predictable workflow, use `writeflag=False`, select a candidate from the printed table, then call the matching `generator` helper manually.

## Input Requirements

The spacing reconstruction assumes the input structures are 2D slabs:

- The c axis is aligned with z, approximately `[0, 0, c]`.
- The a and b lattice vectors do not contain z components.
- There is a unique and clear vacuum region along c.
- The input is not a 3D bulk-like periodic structure.

If these requirements are not met, `combine_lattice()` raises `ValueError` instead of silently producing an incorrect structure.

## Output Checks

A valid generated bilayer should satisfy:

```text
layer_A_top to layer_B_bottom = d
periodic external vacuum = vacuum_final
```

If the spacing looks unusual, check:

- whether the input POSCAR c-axis length is reasonable;
- whether the single-layer structure has a unique vacuum region;
- whether `d` was meant as surface spacing, not center spacing;
- whether you should pass `vacuum=<number>` explicitly.

## Tests

Run the unit tests from the repository root:

```bash
python -m unittest discover -s tests -v
```

The tests cover:

- toy slab spacing and external vacuum;
- heterobilayer vacuum selection;
- wrapped fractional z coordinates;
- explicit `vacuum` override;
- aligned bilayer x/y translation;
- spglib symmetry reports on read/write paths;
- invalid negative parameters, tilted c axis, and bulk-like z distributions;
- POSCAR reading with Cartesian coordinates, scale factors and format variants;
- supercell atom counts for sheared, elongated and left-handed transformation matrices;
- lattice-mismatch handling and strain reports;
- search tables, written files, and the rectangular 100 family.

---

<a id="中文文档"></a>

[English](#twistgenerator) | **中文**

# TwistGenerator

TwistGenerator 是一个用于从 VASP POSCAR/CONTCAR 输入生成二维材料转角双层和 aligned 双层 slab 结构的 Python 工具。默认文档显示英文；中文版本在此处展开查看。

## 核心层间距约定

双层结构的层间距参数 `d` 表示上下两层原子 slab 最近表面之间的目标距离，单位为 Angstrom。

最终双层晶胞的 c 轴长度由两层真实厚度、目标层间距和输入结构原本的外部真空共同决定：

```text
vacuum_A = c_A - thickness_A
vacuum_B = c_B - thickness_B
vacuum_final = max(vacuum_A, vacuum_B)

c_final = thickness_A + d + thickness_B + vacuum_final
```

这意味着：

- `d` 不是最终 c 轴长度。
- `d` 不是两层几何中心之间的距离。
- 默认最终外部真空会取两层输入 slab 中较大的原始外部真空。
- 可以传入 `vacuum=<number>` 显式覆盖最终外部真空。

代码使用最大 periodic z-gap 方法识别 slab 厚度和外部真空。对于原子跨过 fractional z 边界的 slab 结构，这比简单使用 `z_max - z_min` 更稳健。

## 安装

在仓库根目录以 editable 模式安装，修改源码后立即生效：

```bash
pip install -e .
```

各模块位于 `twist_generator/` 包目录下，导入写法为 `twist_generator.<module>`，例如 `from twist_generator.generator import generate_hexagonal_210`。

## 基本设置

读取单层 POSCAR：

```python
from twist_generator.structure import atomic_structure

lattice = atomic_structure("POSCAR")
```

读入时支持 Direct 和 Cartesian 坐标，第 2 行的缩放因子可以是任意值（与 VASP 一致，负值表示目标晶胞体积）。读入后结构一律以缩放因子 `1.0` 和 Direct 坐标保存，后续各步都直接使用真实晶格矢量。文件必须是含元素符号行的 VASP5 格式，VASP4 格式会抛出 `ValueError`。

读入结构时默认不运行对称性检查。需要时启用 spglib 对称性报告：

```python
lattice = atomic_structure("POSCAR", symcheck=True)
```

此时会打印一行摘要，例如：

```text
Input symmetry: SG 191 P6/mmm, Hall 480 -P 6 2, point group 6/mmm, operations 24 (symprec=1e-05, angle_tolerance=-1)
```

## 对称性分析

对称性分析使用 `spglib` 实现。任何 `atomic_structure` 对象都可以直接查询或打印对称性：

```python
info = lattice.get_symmetry(symprec=1e-5, angle_tolerance=-1.0)
lattice.print_symmetry(label="Monolayer symmetry")
```

返回的 `info` 字典包含：

```python
{
    "found": True,
    "number": 191,
    "international": "P6/mmm",
    "hall_number": 480,
    "hall": "-P 6 2",
    "pointgroup": "6/mmm",
    "n_operations": 24,
}
```

`print_POSCAR()` 写出文件后默认不输出对称性报告。需要时启用：

```python
bilayer.print_POSCAR("CONTCAR", symcheck=True)
```

## `generator` 模块

当你希望直接生成并写出结构文件时，使用 `twist_generator.generator`。所有 `generate_*` 函数同时返回生成的双层 `atomic_structure`。

### 六角晶格 210 转角

```python
from twist_generator.structure import atomic_structure
from twist_generator.generator import generate_hexagonal_210

lattice = atomic_structure("POSCAR")

generate_hexagonal_210(
    m=7,
    n=3,
    lattice=lattice,
    d=3.35,
    filename="twisted_hex_210.vasp",
)
```

### 方形晶格转角

```python
from twist_generator.generator import generate_square_100, generate_square_110

generate_square_100(
    m=5,
    n=2,
    lattice=lattice,
    d=3.35,
    filename="twisted_square_100.vasp",
)

generate_square_110(
    m=5,
    n=2,
    lattice=lattice,
    d=3.35,
    filename="twisted_square_110.vasp",
)
```

### 矩形晶格 100 转角

对矩形晶格（a ⟂ b，|a| ≠ |b|），两层超胞关于 [100] 轴互为镜像，由四个整数 `(m, n, p, q)` 确定：

```text
第 1 层:  a1' = m*a + n*b    b1' = -p*a + q*b
第 2 层:  a2' = m*a - n*b    b2' = p*a + q*b
```

两层超胞的边长完全相同。当 `a1'` 与 `b1'` 垂直，即 `p/q = n*b^2 / (m*a^2)` 时两层严格公度，这要求 `b^2/a^2` 为有理数；否则剩余的剪切由 B 层应变吸收（见下文「晶格失配」），打印出的应变值给出其大小。`(m, n, p, q)` 可以用 `search_rectangular_100` 选取。对方形晶格取 `p = n`、`q = m` 时，结果与 `generate_square_100(m, n)` 完全相同。

```python
from twist_generator.generator import generate_rectangular_100

generate_rectangular_100(
    m=2,
    n=1,
    p=1,
    q=1,
    lattice=lattice,
    d=3.5,
    filename="rect_100_2_1_1_1.vasp",
)
```

### Aligned 异质双层

```python
from twist_generator.structure import atomic_structure
from twist_generator.generator import generate_aligned

lattice_a = atomic_structure("POSCAR_A")
lattice_b = atomic_structure("POSCAR_B")

generate_aligned(
    latticeA=lattice_a,
    latticeB=lattice_b,
    m=4,
    n=5,
    d=3.35,
    vacuum=18.0,
    translation=[0.0, 0.0, 0.0],
    filename="aligned_4_5.vasp",
)
```

可用 helper：

```python
generate_bilayer(P1, P2, lattice, d=4, filename='CONTCAR', vacuum=None, symcheck=False, symprec=1e-5, angle_tolerance=-1.0, **kargs)
generate_square_100(m, n, **kargs)
generate_square_110(m, n, **kargs)
generate_hexagonal_210(m, n, **kargs)
generate_rectangular_100(m, n, p, q, lattice, **kargs)
generate_aligned(latticeA, latticeB, m, n, d=4, filename='CONTCAR', vacuum=None, symcheck=False, symprec=1e-5, angle_tolerance=-1.0, **kargs)
```

`generator` helper 默认不运行对称性检查。传入 `symcheck=True` 可启用输出对称性报告。

## `build` 模块

当你希望拿到结构对象而不是立即写文件时，使用 `twist_generator.build`。

### 用显式变换矩阵构造转角双层

```python
from twist_generator.build import build_bilayer

P1 = [[7, -3, 0], [3, 4, 0], [0, 0, 1]]
P2 = [[7, -4, 0], [4, 3, 0], [0, 0, 1]]

bilayer = build_bilayer(
    P1=P1,
    P2=P2,
    d=3.35,
    lattice=lattice,
    use_axis='A',
    translation=[0.0, 0.0, 0.0],
    vacuum=None,
)

bilayer.print_POSCAR("CONTCAR")
```

`use_axis='A'` 表示保留 A 层的面内晶格基矢，并将 B 层匹配到 A 层；`use_axis='B'` 则相反。

打印的转角是把 B 层超胞映射到 A 层超胞的面内形变中的旋转部分。严格公度的转角双层中，它等于两层 `a` 矢量之间的夹角；矩形 100 族中等于 `2*atan(n*b / (m*a))`。

### 晶格失配

两层的面内晶胞不必完全相同。`combine_lattice`（以及所有 builder 和 generator）保留 `use_axis` 指定层的面内晶胞，另一层保持分数坐标不变、被应变到该晶胞上。晶胞不一致时，会打印施加在被应变层上的两个主应变：

```text
-1.9608% / -1.9608% principal strain was applied on layer B to match layer A
```

任一主应变超过 5% 时，这一行以 `WARNING: large lattice mismatch! ` 开头，结构仍然照常生成。晶胞一致时不打印任何内容。`use_axis` 只能是 `'A'` 或 `'B'`，其他值会抛出 `ValueError`。

### 两种材料的 aligned 双层

```python
from twist_generator.build import build_bilayer_aligned

bilayer = build_bilayer_aligned(
    P1=[[4, 0, 0], [0, 4, 0], [0, 0, 1]],
    P2=[[5, 0, 0], [0, 5, 0], [0, 0, 1]],
    d=3.35,
    lattA=lattice_a,
    lattB=lattice_b,
    use_axis='A',
    translation=[0.25, 0.0, 0.0],
    vacuum=18.0,
)

bilayer.print_POSCAR("aligned.vasp")
```

可用 builder：

```python
build_bilayer(P1, P2, d, lattice, use_axis='A', translation=[0., 0., 0.], vacuum=None)
build_bilayer_aligned(P1, P2, d, lattA, lattB, use_axis='A', translation=[0., 0., 0.], vacuum=None)
build_trilayer_ABC_hex(P1, P2, P3, d, lattA, lattB, lattC, autocorrection=True)
```

`build_trilayer_ABC_hex` 是保留的三层结构 workflow；当前层间距测试主要覆盖双层结构。

## `search` 模块

使用 `twist_generator.search` 可以在真正生成结构之前列出 commensurate cell 候选。每个搜索函数都逐行打印制表符分隔的表格，并以元组列表的形式返回同样的行。六角和方形转角搜索的列为：

```text
m    n    angle(deg)    atom_count
```

`atom_count` 是双层的总原子数。矩形 100 搜索的列为：

```text
m    n    p    q    angle(deg)    atom_count    strain_percent
```

返回的行中应变是小数（如 `0.00957`），打印的表格中是百分数。aligned 搜索的列为：

```text
m    n    supercell_length    strain_percent
```

`writeflag=True` 时，转角搜索把每个候选写到 `'<angle>_<atom_count>.vasp'`（角度保留三位小数），aligned 搜索写到 `'<m>_<n>.vasp'`。

### 搜索六角晶格候选

```python
from twist_generator.structure import atomic_structure
from twist_generator.search import search_hexagonal_210

lattice = atomic_structure("POSCAR")

search_hexagonal_210(
    Mcut=20,
    lattice=lattice,
    writeflag=False,
)
```

选定打印出的 `(m, n)` 后，再用 `generator` 生成结构：

```python
from twist_generator.generator import generate_hexagonal_210

generate_hexagonal_210(
    m=13,
    n=6,
    lattice=lattice,
    d=3.35,
    filename="hex_13_6.vasp",
)
```

### 搜索方形晶格候选

方形晶格只有两族转角，分别绕 [100] 和 [110] 方向，对应 `generate_square_100` 和 `generate_square_110`。

```python
from twist_generator.search import search_square_100, search_square_110

search_square_100(Mcut=20, lattice=lattice, writeflag=False)
search_square_110(Mcut=20, lattice=lattice, writeflag=False)
```

`m`、`n` 同为奇数时，超胞是 moiré 原胞的 2 倍，同一转角会在另一族中以 `((m+n)/2, (m-n)/2)` 出现，原子数减半。两个搜索默认跳过这些组合，传入 `primitive_only=False` 可列出它们。

### 搜索矩形晶格 100 候选

```python
from twist_generator.search import search_rectangular_100

rows = search_rectangular_100(Mcut=3, lattice=lattice, strain_tol=0.01)
```

对单原子的 3.30 Å × 4.62 Å 晶胞，输出为：

```text
1	1	2	1	109.470	6	0.957%
1	2	4	1	141.056	18	0.637%
1	3	6	1	153.473	38	0.452%
2	1	1	1	70.530	6	0.957%
2	3	3	1	129.520	22	0.782%
3	1	2	3	50.480	22	0.782%
3	2	9	7	85.588	78	0.809%
```

对每组互质的 `(m, n)`，搜索保留最大主应变低于 `strain_tol` 的最小 `q`（上限为 `Qcut`，默认 `4*Mcut`）。晶格必须满足 γ = 90°，否则抛出 `ValueError`。选定一行后交给 generator：

```python
generate_rectangular_100(m=2, n=1, p=1, q=1, lattice=lattice, d=3.5, filename="rect.vasp")
```

输出为：

```text
The rotation angle is 70.530 deg
0.9569% / -0.9478% principal strain was applied on layer B to match layer A
```

### 搜索 aligned 异质双层

```python
from twist_generator.search import search_aligned

search_aligned(
    Mcut=30,
    latticeA=lattice_a,
    latticeB=lattice_b,
    strain_tol=0.001,
    writeflag=False,
)
```

最稳妥的流程是使用 `writeflag=False` 只打印候选，选定后再手动调用对应的 `generator` helper。

## 输入结构要求

当前层间距重建逻辑假设输入是二维 slab：

- c 轴沿 z 方向，近似 `[0, 0, c]`。
- a/b 晶格矢量没有 z 分量。
- c 方向存在唯一且清晰的外部真空区域。
- 输入不是 3D bulk-like 周期结构。

如果不满足这些条件，`combine_lattice()` 会抛出 `ValueError`，避免静默生成错误结构。

## 输出结构检查

生成的双层结构应满足：

```text
layer_A_top 到 layer_B_bottom 的距离 = d
周期边界方向的外部真空 = vacuum_final
```

如果层间距看起来不正常，优先检查：

- 输入 POSCAR 的 c 轴长度是否合理；
- 单层结构是否有唯一的真空区；
- `d` 是否被当作表面间距，而不是中心距；
- 是否需要显式传入 `vacuum=<number>`。

## 测试

在仓库根目录运行单元测试：

```bash
python -m unittest discover -s tests -v
```

测试覆盖：

- toy slab 的层间距和外部真空；
- 异质双层自动选择较大外部真空；
- wrapped fractional z 坐标；
- 显式 `vacuum` 覆盖；
- aligned 双层 x/y 平移；
- spglib 在读入和写出路径上的对称性报告；
- 负参数、倾斜 c 轴和 bulk-like z 分布等异常输入；
- 含 Cartesian 坐标、缩放因子和格式变体的 POSCAR 读入；
- 剪切、狭长和左手系变换矩阵下的超胞原子数；
- 晶格失配处理与应变提示；
- 搜索表格、写出的文件以及矩形 100 族。
