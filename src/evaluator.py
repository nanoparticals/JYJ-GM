"""共用的局部弛豫。只有满足几何条件和力收敛标准的结构才能进入结果集。"""

from dataclasses import dataclass

import numpy as np
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from ase.optimize import BFGS

from .calculators import get_calculator
from .surface import Surface


@dataclass
class Evaluation:
    """只有实际启动过 BFGS 才填写 steps，初始即收敛时为 0。"""

    status: str
    atoms: Atoms | None = None
    steps: int | None = None
    energy: float | None = None
    fmax: float | None = None


class Evaluator:
    def __init__(self, surface: Surface, cfg: dict, *, calc=None):
        self.surface = surface
        self.calc = get_calculator(cfg["calculator"], surface) if calc is None else calc
        self.fmax = cfg["relax"]["fmax"]
        self.steps = cfg["relax"]["steps"]

    def relax(self, start: Atoms, x: np.ndarray) -> Evaluation:
        """保存弛豫前的搜索变量及弛豫后的能量和力。所有算法直接最小化总能量。"""
        reason = self.surface.invalid_reason(start)
        if reason:
            return Evaluation(reason)

        result = self._optimize(start)
        if result.atoms is not None:
            result.atoms.info["proposal"] = x.tolist()
        return result

    def relax_slab(self) -> Evaluation:
        """用与候选结构相同的固定层、势函数和收敛条件得到该晶胞的基底参考能。"""
        return self._optimize(self.surface.slab, clean=True)

    def _optimize(self, start: Atoms, *, clean=False) -> Evaluation:
        atoms = start.copy()
        atoms.calc = self.calc
        optimizer = BFGS(atoms, logfile=None)
        try:
            converged = optimizer.run(fmax=self.fmax, steps=self.steps)
            energy = float(atoms.get_potential_energy())
            # 收敛只看自由原子。保存原始力，ASE 读取时会根据 FixAtoms 恢复约束。
            fmax = float(np.linalg.norm(atoms.get_forces(), axis=1).max())
            forces = atoms.get_forces(apply_constraint=False)
        except (FloatingPointError, np.linalg.LinAlgError):
            return Evaluation("numerical_error", steps=optimizer.nsteps)

        if not np.isfinite(energy) or not np.isfinite(forces).all():
            return Evaluation("nonfinite_result", steps=optimizer.nsteps)
        reason = None if clean else self.surface.invalid_reason(atoms)
        if reason or not converged:
            return Evaluation(reason or "not_converged", None, optimizer.nsteps, energy, fmax)
        atoms.info = dict(steps=optimizer.nsteps, fmax=fmax)
        atoms.calc = SinglePointCalculator(atoms, energy=energy, forces=forces)
        return Evaluation("accepted", atoms, optimizer.nsteps, energy, fmax)
