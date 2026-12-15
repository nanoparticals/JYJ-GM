"""表面原胞与整数超胞。矩阵按行作用于 ASE 晶胞的前两个基矢。"""

from itertools import product
from math import ceil, sqrt

import numpy as np
from ase import Atoms
from ase.build import fcc100, fcc110, fcc111, make_supercell
from ase.constraints import FixAtoms

FACETS = {"fcc100": fcc100, "fcc110": fcc110, "fcc111": fcc111}


def area_ratio(matrix) -> int:
    """面内面积倍率等于变换矩阵的行列式，取正值以保持右手系。"""
    (a, b), (c, d) = matrix
    return a * d - b * c


def validate_matrix(matrix) -> None:
    if (
        not isinstance(matrix, list)
        or len(matrix) != 2
        or any(not isinstance(row, list) or len(row) != 2 for row in matrix)
        or any(type(n) is not int for row in matrix for n in row)
        or area_ratio(matrix) <= 0
    ):
        raise ValueError("晶胞变换需要行列式为正的 2×2 整数矩阵")


def build_slab(cfg: dict) -> Atoms:
    """先构造超胞再按层标签加约束，保留法向高度和真空。"""
    build = FACETS[cfg["facet"]]
    matrix = cfg["matrix"]
    symbol, size, vacuum = cfg["element"], cfg["size"], cfg["vacuum"]
    if matrix is None:
        orthogonal = cfg["orthogonal"] if build is fcc111 else True
        slab = build(symbol, size=tuple(size), vacuum=vacuum, orthogonal=orthogonal)
    else:
        validate_matrix(matrix)
        primitive = build(symbol, size=(1, 1, size[2]), vacuum=vacuum)
        transform = np.eye(3, dtype=int)
        transform[:2, :2] = matrix
        slab = make_supercell(primitive, transform, order="atom-major")

    fixed = np.isin(slab.get_tags(), cfg["fixed_layers"])
    if fixed.any():
        slab.set_constraint(FixAtoms(mask=fixed))
    return slab


def _enumerate(surface: dict, first: int, last: int):
    """按 HASGO/ASOP 的边长比和夹角筛选。用实际晶面度量推广到非方形原胞。"""
    facet = surface["facet"]
    primitive = FACETS[facet](surface["element"], (1, 1, 1), a=1.0, vacuum=1.0)
    basis = primitive.cell.array[:2, :2]
    # |u|² < 3 A / sin(60°)，由最小奇异值换算到整数坐标的搜索半径。
    max_length = sqrt(3 * last * abs(np.linalg.det(basis)) / np.sin(np.pi / 3))
    radius = ceil(max_length / np.linalg.svd(basis, compute_uv=False).min())
    positive = range(1, radius + 1)
    signed = range(-radius, radius + 1)
    seen = set()
    for a, b, c, d in product(positive, signed, signed, positive):
        ratio = a * d - b * c
        if not first <= ratio <= last or 4 * a * d < (b + c) ** 2:
            continue
        # 保留 ASOP 中对称部分处于边界的矩阵，例如表 S1 的 [[1,3],[-1,1]]。
        matrix = [[a, b], [c, d]]
        u, v = matrix @ basis
        lu, lv = np.linalg.norm(u), np.linalg.norm(v)
        if lu < lv - 1e-10 or lu >= 3 * lv - 1e-10:
            continue
        cosine = np.dot(u, v) / (lu * lv)
        # 方格保留 ASOP 的取向顺序。非方格允许原胞度量给直角带来的舍入误差。
        if not (0 if facet == "fcc100" else -1e-10) <= cosine <= 0.5 + 1e-10:
            continue
        # 方格沿用公开 ASOP 的有序边长去重。其他晶面同时区分面积和方向。
        key = (round(lu, 9), round(lv, 9))
        if facet != "fcc100":
            key += (ratio, a, b) if facet == "fcc110" else (ratio,)
        if key not in seen:
            seen.add(key)
            yield matrix


def cell_matrices(cfg: dict) -> list:
    """自动枚举和手工指定可以合并使用，显式矩阵保留用户给出的取向。"""
    options = cfg["variable_cell"]
    matrices = []
    if options["area_range"] is not None:
        matrices.extend(_enumerate(cfg["surface"], *options["area_range"]))
    for matrix in options["matrices"]:
        if matrix not in matrices:
            matrices.append(matrix)
    if not matrices:
        raise ValueError("没有可搜索的晶胞，请检查 variable_cell.area_range 和 matrices")
    return sorted(matrices, key=area_ratio)
