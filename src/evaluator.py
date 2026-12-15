"""共用的局部弛豫。只有满足几何条件和力收敛标准的结构才能进入结果集。"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.calculators.emt import EMT, parameters
from ase.calculators.singlepoint import SinglePointCalculator
from ase.optimize import BFGS

from .surface import Surface


def get_calculator(cfg: dict, surface: Surface):
    if cfg["name"] == "emt":
        symbols = (surface.slab + surface.adsorbates).get_chemical_symbols()
        unsupported = set(symbols) - parameters.keys()
        if unsupported:
            raise ValueError(f"EMT 不支持元素 {sorted(unsupported)}，请更换计算器")
        return EMT()
    if cfg["name"] != "mace":
        raise ValueError("calculator.name 应为 emt 或 mace")
    if not isinstance(cfg["model_path"], str):
        raise ValueError("请在 calculator.model_path 指定本地 MACE 模型文件")
    path = Path(cfg["model_path"]).expanduser()
    if not path.is_file():
        raise FileNotFoundError("请在 calculator.model_path 指定本地 MACE 模型文件")
    if cfg["dtype"] not in ("float32", "float64"):
        raise ValueError("calculator.dtype 应为 float32 或 float64")
    if not isinstance(cfg["device"], str) or not cfg["device"].strip():
        raise ValueError("请指定 calculator.device，例如 cpu 或 cuda")
    try:
        from mace.calculators import MACECalculator
    except ImportError as exc:
        raise ImportError("使用 MACE 需要额外安装 PyTorch 和 mace-torch") from exc
    return MACECalculator(
        model_paths=str(path.resolve()), device=cfg["device"], default_dtype=cfg["dtype"]
    )


@dataclass
class Evaluation:
    """只有实际启动过 BFGS 才填写 steps，初始即收敛时为 0。"""

    status: str
    atoms: Atoms | None = None
    steps: int | None = None
    energy: float | None = None
    fmax: float | None = None


class Evaluator:
    def __init__(self, surface: Surface, cfg: dict):
        self.surface = surface
        self.calc = get_calculator(cfg["calculator"], surface)
        self.fmax = cfg["relax"]["fmax"]
        self.steps = cfg["relax"]["steps"]

    def relax(self, start: Atoms, x: np.ndarray) -> Evaluation:
        """保存弛豫前的搜索变量及弛豫后的能量和力。所有算法直接最小化总能量。"""
        reason = self.surface.invalid_reason(start)
        if reason:
            return Evaluation(reason)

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
        reason = self.surface.invalid_reason(atoms)
        if reason or not converged:
            return Evaluation(reason or "not_converged", None, optimizer.nsteps, energy, fmax)
        atoms.info = dict(proposal=x.tolist(), steps=optimizer.nsteps, fmax=fmax)
        atoms.calc = SinglePointCalculator(atoms, energy=energy, forces=forces)
        return Evaluation("accepted", atoms, optimizer.nsteps, energy, fmax)
