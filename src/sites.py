"""按表面顶层的周期 Delaunay 三角剖分产生吸附位点。"""

from itertools import product

import numpy as np
from ase.geometry import get_distances
from scipy.spatial import Delaunay


def adsorption_sites(slab, basis):
    """顶层原子、三角形边中点和外心分别对应顶位、桥位和空位。"""
    # 先加入面内周期镜像，三角剖分后只保留用户放置盒内的位点。
    plane = slab.cell.array[:2, :2]
    top = slab.get_scaled_positions()[slab.get_tags() == 1, :2]
    shifts = np.array(list(product((-1, 0, 1), repeat=2)))
    points = (top + shifts[:, None, :]).reshape(-1, 2) @ plane
    triangles = points[Delaunay(points).simplices]
    bridges = (triangles + np.roll(triangles, 1, axis=1)) / 2

    # 由外心到三个顶点的距离相等，解出相对第一个顶点的偏移量。
    edges = triangles[:, 1:] - triangles[:, :1]
    valid = np.abs(np.linalg.det(edges)) > 1e-10
    edges = edges[valid]
    rhs = np.sum(edges**2, axis=2, keepdims=True)
    centers = triangles[valid, 0] + np.linalg.solve(2 * edges, rhs)[:, :, 0]

    sites = np.vstack((points, bridges.reshape(-1, 2), centers))
    box = basis[:2, :2]
    fractional = np.round(sites @ np.linalg.inv(box), 10)
    inside = ((fractional >= 0) & (fractional < 1)).all(axis=1)
    return np.unique(fractional[inside], axis=0) @ box


class SiteGenerator:
    """给定晶胞和组成，只计算一次位点间的面内距离和原子间距下界。"""

    def __init__(self, surface, rng):
        self.rng = rng
        self.low = surface.origin[2]
        self.high = self.low + surface.basis[2, 2]
        slab = surface.slab
        self.xy = adsorption_sites(slab, surface.basis)
        # 列索引先放基底原子，再放所有候选位点。法向距离在随机取高后补上。
        plane = np.vstack((slab.positions[:, :2], self.xy))
        flat = np.column_stack((plane, np.zeros(len(plane))))
        _, distances = get_distances(flat[len(slab) :], flat, cell=slab.cell, pbc=slab.pbc)
        self.lateral_sq = distances**2
        self.slab_z = slab.positions[:, 2]

        # 大原子优先取位。按原顺序写回，搜索变量仍与配置中的元素一一对应。
        numbers = surface.adsorbates.numbers
        self.order = sorted(
            range(len(numbers)), key=lambda i: -surface.distances[numbers[i], numbers[i]]
        )
        self.minimum_sq = []
        others = slab.numbers.tolist()
        for i in self.order:
            self.minimum_sq.append(
                np.array([surface.distances[numbers[i], n] ** 2 for n in others])
            )
            others.append(numbers[i])

    def sample(self):
        """逐个原子从满足周期距离条件的位点中随机选择，放不下时重新取样。"""
        n = len(self.order)
        if len(self.xy) < n:
            return None
        for _ in range(10):
            indices = list(range(len(self.slab_z)))
            heights = self.slab_z.tolist()
            available = np.ones(len(self.xy), dtype=bool)
            positions = np.empty((n, 3))
            for i, minimum in zip(self.order, self.minimum_sq, strict=True):
                z = self.rng.uniform(self.low, self.high, len(self.xy))
                distance_sq = self.lateral_sq[:, indices] + (z[:, None] - heights) ** 2
                valid = np.flatnonzero(available & np.all(distance_sq >= minimum, axis=1))
                if not len(valid):
                    break
                site = self.rng.choice(valid)
                available[site] = False
                positions[i] = (*self.xy[site], z[site])
                indices.append(len(self.slab_z) + site)
                heights.append(z[site])
            else:
                return positions
        return None
