"""Au(111) 等 fcc 表面的建模，以及吸附原子坐标和搜索变量之间的转换。"""

from collections.abc import Iterator
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.build import fcc111
from ase.constraints import FixAtoms
from ase.geometry import find_mic
from ase.io import read, write
from ase_ga.startgenerator import StartGenerator
from ase_ga.utilities import (
    atoms_too_close,
    atoms_too_close_two_sets,
    closest_distances_generator,
    get_all_atom_types,
)
from scipy.optimize import linear_sum_assignment


def build_slab(slab_cfg: dict) -> Atoms:
    """按层号固定原子。未固定的基底层只在 BFGS 弛豫时移动。"""
    slab = fcc111(
        slab_cfg["element"],
        size=tuple(slab_cfg["size"]),
        vacuum=slab_cfg["vacuum"],
        orthogonal=slab_cfg["orthogonal"],
    )
    fixed = np.isin(slab.get_tags(), slab_cfg["fix_tag_list"])
    if fixed.any():
        slab.set_constraint(FixAtoms(mask=fixed))
    return slab


class Surface:
    """每个候选始终按 [基底, 吸附原子] 排列，搜索维数为 3 × 吸附原子数。"""

    def __init__(self, cfg: dict):
        self.slab = build_slab(cfg["slab"])
        self.species = cfg["adsorb"]["species"]
        self.n_top = len(self.species)
        self.top_z = self.slab.positions[:, 2].max()
        self.adsorbate = Atoms(numbers=self.species)
        self.adsorbate.set_tags(np.arange(self.n_top) + self.slab.get_tags().max() + 1)

        # 以三个基矢作为行向量。斜晶胞也可用 q @ basis 还原笛卡尔坐标。
        box = cfg["placement_box"]
        self.origin = np.array([0, 0, self.top_z + box["z_offset"]])
        self.basis = np.array(
            [
                self.slab.cell[0] * box["v1_scale"],
                self.slab.cell[1] * box["v2_scale"],
                [0, 0, box["v3_height"]],
            ]
        )
        self.inverse = np.linalg.inv(self.basis)
        self.periodic = np.array([box["v1_scale"] == 1, box["v2_scale"] == 1, False])
        search = cfg["search"]
        self.blmin = closest_distances_generator(
            get_all_atom_types(self.slab, self.species), search["ratio_covalent"]
        )
        self.max_attempts = search["max_init_attempts"]
        # ase-ga 的算子调用 randint，因此给它独立的 RandomState，不改全局种子。
        self.generator = StartGenerator(
            self.slab,
            self.species,
            self.blmin,
            box_to_place_in=[self.origin, self.basis],
            rng=np.random.RandomState(search["seed"]),
        )

    def random_candidate(self) -> Atoms:
        atoms = self.generator.get_new_candidate(maxiter=self.max_attempts)
        if atoms is None:
            raise RuntimeError(
                f"尝试 {self.max_attempts} 次后仍无法生成结构。请检查放置盒、共价半径比例和原子数"
            )
        # StartGenerator 会把同类元素分组，例如 Au/Pt/Au 可能变为 Au/Au/Pt。
        # 统一恢复用户给的顺序，确保不同个体的第 i 个三元组代表同一种元素。
        top = atoms[-self.n_top :]
        order = []
        for z in self.species:
            order.append(next(i for i in np.flatnonzero(top.numbers == z) if i not in order))
        return self._assemble(top.positions[order])

    def initial_candidates(self, size: int, path=None, *, refill=False) -> Iterator[Atoms]:
        """按需提供未弛豫的起点，调用方收到 size 个合格结构后停止迭代。

        显式提供轨迹时先校验所有帧。只有开启 refill 才会在读完后继续随机生成。
        """
        supplied = []
        if path is not None:
            supplied = read(path, index=":", format="traj")
            if len(supplied) != size:
                raise ValueError(f"初始轨迹含 {len(supplied)} 帧，与 population_size={size} 不同")
            # 开始昂贵的局部弛豫前，先检查整批结构。
            supplied = [self.check_initial(atoms) for atoms in supplied]
            yield from supplied
            if not refill:
                return

        # 两步调用会重启相同随机序列，补采时跳过已提交过的结构。
        previous = {atoms.positions.tobytes() for atoms in supplied}
        for _ in range(3 * size - len(supplied)):
            atoms = self.random_candidate()
            if atoms.positions.tobytes() not in previous:
                yield atoms

    def _assemble(self, xyz: np.ndarray) -> Atoms:
        """从相同的基底和吸附部分模板出发，保证层号与原子顺序一致。"""
        top = self.adsorbate.copy()
        top.set_positions(xyz)
        return self.slab + top

    def encode(self, atoms: Atoms) -> np.ndarray:
        """将吸附部分编码成一维向量，保持元素的原始顺序。"""
        positions = atoms.positions[-self.n_top :]
        return ((positions - self.origin) @ self.inverse).ravel()

    def decode(self, x: np.ndarray) -> Atoms:
        """每次都从干净表面构建结构，防止上一轮的基底形变或计算器泄漏。"""
        xyz = self.origin + np.asarray(x).reshape(self.n_top, 3) @ self.basis
        return self._assemble(xyz)

    def bound(self, proposal: np.ndarray) -> np.ndarray:
        """整胞的面内方向按周期回绕，其他方向在盒壁反射，避免大量坐标堆到边界。"""
        x = np.asarray(proposal, dtype=float).reshape(self.n_top, 3).copy()
        x[:, self.periodic] %= 1.0
        outside = (x < 0) | (x > 1)
        x[outside] = 1.0 - np.abs(1.0 - x[outside] % 2.0)
        return x.ravel()

    def align(self, x: np.ndarray, reference: np.ndarray) -> np.ndarray:
        """在等价的同元素排列和周期镜像中，选取离参考结构最近的表示。"""
        ref = reference.reshape(self.n_top, 3)
        delta = (x.reshape(1, self.n_top, 3) - ref[:, None, :]) @ self.basis
        # 在真实晶胞中求最短镜像，才能正确处理非正交的表面。
        vectors, lengths = find_mic(delta.reshape(-1, 3), self.slab.cell, self.periodic)
        costs = lengths.reshape(self.n_top, self.n_top)
        species = self.adsorbate.numbers
        costs[species[:, None] != species[None, :]] = np.inf
        rows, cols = linear_sum_assignment(costs)
        matched = vectors.reshape(self.n_top, self.n_top, 3)[rows, cols]
        # 暂时不回绕。跨边界的 0.99 和 0.01 应在 1.00 附近取平均。
        return (ref + matched @ self.inverse).ravel()

    def check_initial(self, atoms: Atoms) -> Atoms:
        """检查外部初始轨迹，约束以当前 YAML 为准。只接收尚未弛豫的结构。"""
        n = len(self.slab)
        if (
            len(atoms) != n + self.n_top
            or not np.array_equal(atoms.numbers[:n], self.slab.numbers)
            or not np.array_equal(atoms.numbers[n:], self.species)
        ):
            raise ValueError("初始轨迹的原子数、元素或排列与当前配置不符")
        if (
            not np.allclose(atoms.cell, self.slab.cell)
            or not np.array_equal(atoms.pbc, self.slab.pbc)
            or not np.allclose(atoms.positions[:n], self.slab.positions)
        ):
            raise ValueError("初始轨迹的晶胞、周期性或基底与当前配置不符，请使用原始 pop_init.traj")
        x = self.encode(atoms)
        if not np.isfinite(x).all() or np.any(x < -1e-8) or np.any(x > 1 + 1e-8):
            raise ValueError("初始轨迹中的吸附原子超出放置盒")
        return self._assemble(atoms.positions[n:])

    def invalid_reason(self, atoms: Atoms) -> str | None:
        """用周期镜像检查碰撞，只检验包含吸附原子的配对。"""
        if not np.isfinite(atoms.positions).all():
            return "nonfinite_positions"
        top = atoms[-self.n_top :]
        if (
            top.positions[:, 2].min() <= self.top_z
            or top.positions[:, 2].max() >= self.slab.cell[2, 2]
        ):
            return "outside_surface"
        top.wrap()
        if atoms_too_close(top, self.blmin) or atoms_too_close_two_sets(
            top, atoms[: -self.n_top], self.blmin
        ):
            return "too_close"
        return None


def generate_initial_population(cfg: dict) -> Atoms:
    """将随机生成的未弛豫结构写入 io.pop_init_traj，返回带有固定层约束的基底。"""
    from utils.settings import normalize_config

    cfg = normalize_config(cfg)
    surface = Surface(cfg)
    population = [surface.random_candidate() for _ in range(cfg["search"]["population_size"])]
    path = Path(cfg["io"]["pop_init_traj"])
    path.parent.mkdir(parents=True, exist_ok=True)
    write(path, population, format="traj")
    return surface.slab
