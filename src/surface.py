"""把不同表面、不同超胞上的吸附原子坐标映射到统一的单位盒。"""

import numpy as np
from ase import Atoms
from ase.geometry import get_distances
from ase.io import read
from ase_ga.startgenerator import StartGenerator
from ase_ga.utilities import (
    atoms_too_close,
    atoms_too_close_two_sets,
    closest_distances_generator,
    get_all_atom_types,
)

from .lattice import build_slab
from .sites import SiteGenerator


class NoInitialPool(RuntimeError):
    """当前晶胞与组成未能形成足够的合格起点。"""


class Surface:
    """原子的顺序始终为基底在前、吸附物在后。每个吸附原子对应三个搜索变量。"""

    def __init__(self, cfg: dict, seed: int, *, slab: Atoms | None = None):
        self.slab = build_slab(cfg) if slab is None else slab.copy()
        self.adsorbates = Atoms(cfg["adsorbates"])
        self.n = len(self.adsorbates)
        self.adsorbates.set_tags(self.slab.get_tags().max() + 1 + np.arange(self.n))

        # 行向量形式的基矢也能描述非正交晶胞。高度相对干净表面的最高点。
        a, b = cfg["scale"]
        low, high = cfg["height"]
        self.top = self.slab.positions[:, 2].max()
        self.floor = max(0.0, self.top + cfg["relaxed_min_height"])
        self.origin = np.array([0, 0, self.top + low])
        self.basis = np.array([a * self.slab.cell[0], b * self.slab.cell[1], [0, 0, high - low]])
        self.inverse = np.linalg.inv(self.basis)
        self.periodic = np.array([a == 1, b == 1, False])

        types = get_all_atom_types(self.slab, self.adsorbates.numbers)
        self.distances = closest_distances_generator(types, cfg["distance_ratio"])
        self.contact_limits = None
        if cfg["repair_contacts"]:
            # 每行对应一个活性原子。前 n 列为活性区，其余为基底，排除原子自身。
            active = self.adsorbates.numbers
            all_numbers = np.r_[active, self.slab.numbers]
            self.contact_limits = np.array(
                [[self.distances[i, j] for j in all_numbers] for i in active]
            )
            np.fill_diagonal(self.contact_limits, 0)
        rng = np.random.RandomState(seed)
        if cfg["initialization"] == "delaunay":
            self.generator = SiteGenerator(self, rng)
        else:
            self.generator = StartGenerator(
                self.slab,
                cfg["adsorbates"],
                self.distances,
                box_to_place_in=[self.origin, self.basis],
                rng=rng,
            )

    def _assemble(self, positions: np.ndarray) -> Atoms:
        """每次从相同的干净表面开始，弛豫后的基底位移不会传给下一次搜索。"""
        atoms = self.slab + self.adsorbates
        atoms.positions[-self.n :] = positions
        return atoms

    def encode(self, atoms: Atoms) -> np.ndarray:
        positions = atoms.positions[-self.n :]
        return ((positions - self.origin) @ self.inverse).ravel()

    def decode(self, x: np.ndarray) -> Atoms:
        return self._assemble(self.origin + x.reshape(self.n, 3) @ self.basis)

    def bound(self, x: np.ndarray) -> np.ndarray:
        """完整晶胞的面内坐标按周期回绕，局部放置盒和高度方向在边界反射。"""
        q = np.asarray(x, dtype=float).reshape(self.n, 3).copy()
        q[:, self.periodic] %= 1
        outside = (q < 0) | (q > 1)
        q[outside] = 1 - np.abs(1 - q[outside] % 2)
        return q.ravel()

    def correct(self, x: np.ndarray) -> np.ndarray:
        """只修正提案坐标。弛豫前后仍由 invalid_reason 按相同的距离标准筛选。"""
        x = self.bound(x)
        if self.contact_limits is None or not np.isfinite(x).all():
            return x
        for _ in range(10):
            active = self.origin + x.reshape(self.n, 3) @ self.basis
            vectors, lengths = get_distances(
                active,
                np.vstack((active, self.slab.positions)),
                cell=self.slab.cell,
                pbc=self.slab.pbc,
            )
            i, j = np.where(lengths < self.contact_limits)
            if not len(i):
                break
            # 最近周期镜像间的重叠量由两原子平分，碰到基底时只移动活性原子。
            d = lengths[i, j]
            direction = vectors[i, j] / np.maximum(d[:, None], 1e-12)
            same = d < 1e-12
            direction[same, 0] = np.sign(j[same] - i[same])
            gap = 1.02 * self.contact_limits[i, j] - d
            gap[j < self.n] *= 0.5
            np.add.at(active, i, -gap[:, None] * direction)
            x = self.bound((active - self.origin) @ self.inverse)
        return x

    def random_candidate(self) -> Atoms:
        if isinstance(self.generator, SiteGenerator):
            positions = self.generator.sample()
            if positions is None:
                raise NoInitialPool("可用吸附位点不足，请检查放置盒、原子数和最小间距")
            return self._assemble(positions)
        atoms = self.generator.get_new_candidate(maxiter=10_000)
        if atoms is None:
            raise NoInitialPool("无法生成起点，请检查放置盒大小、原子数和最小间距")
        # StartGenerator 会把同元素分组，按配置还原顺序，使第 i 组坐标的元素始终一致。
        top = atoms[-self.n :]
        order = []
        for z in self.adsorbates.numbers:
            order.append(next(i for i in np.flatnonzero(top.numbers == z) if i not in order))
        return self._assemble(top.positions[order])

    def initial_candidates(self, size: int, path=None):
        """随机起点最多尝试三批。指定轨迹时，先校验全部帧且不补采。"""
        if path is None:
            for _ in range(3 * size):
                yield self.random_candidate()
            return

        frames = read(path, index=":", format="traj")
        if len(frames) != size:
            raise ValueError(f"初始轨迹含 {len(frames)} 帧，要求 population={size}")
        template = self.slab + self.adsorbates
        for atoms in frames:
            if (
                not np.array_equal(atoms.numbers, template.numbers)
                or not np.allclose(atoms.cell, self.slab.cell)
                or not np.array_equal(atoms.pbc, self.slab.pbc)
                or not np.allclose(atoms.positions[: -self.n], self.slab.positions)
            ):
                raise ValueError("初始轨迹的元素顺序、晶胞或基底与当前配置不符")
            x = self.encode(atoms)
            if not np.isfinite(x).all() or np.any(x < -1e-8) or np.any(x > 1 + 1e-8):
                raise ValueError("初始轨迹的吸附原子超出了放置盒")
        for atoms in frames:
            yield self._assemble(atoms.positions[-self.n :])

    def invalid_reason(self, atoms: Atoms) -> str | None:
        """在弛豫前后检查吸附原子之间及其与基底间的距离，考虑面内周期镜像。"""
        if not np.isfinite(atoms.positions).all():
            return "nonfinite_positions"
        ads = atoms[-self.n :]
        z = ads.positions[:, 2]
        if z.min() <= self.floor or z.max() >= self.slab.cell[2, 2]:
            return "outside_surface"
        ads.wrap()
        if atoms_too_close(ads, self.distances) or atoms_too_close_two_sets(
            ads, atoms[: -self.n], self.distances
        ):
            return "too_close"
        return None
