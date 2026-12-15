"""所有搜索算法共用的物理评价。一次评价最多启动一次 BFGS。"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.calculators.calculator import Calculator
from ase.calculators.emt import EMT, parameters
from ase.calculators.singlepoint import SinglePointCalculator
from ase.optimize import BFGS
from ase_ga import set_raw_score

from struct_gen import Surface


def get_calculator(calc_cfg: dict) -> Calculator:
    """整次运行复用一个计算器。EMT 路径不导入 torch，也不下载模型。"""
    name = calc_cfg["name"].lower()
    if name == "emt":
        return EMT()
    if name != "mace":
        raise ValueError(f"不支持的计算器 {name}")
    model = Path(calc_cfg.get("model_path") or "").expanduser()
    if not model.is_file():
        raise FileNotFoundError("MACE 需要在 calculator.model_path 指定本地模型文件")
    try:
        from mace.calculators import mace_mp
    except ImportError as exc:
        raise ImportError("使用 MACE 需要安装与设备匹配的 PyTorch 和 mace-torch") from exc
    return mace_mp(
        model=str(model.resolve()),
        device=calc_cfg.get("device", "cpu"),
        default_dtype=calc_cfg.get("default_dtype", "float64"),
    )


def relax_one(atoms: Atoms, calc: Calculator, fmax: float, max_step: int) -> Atoms:
    """就地弛豫，保存原始力和能量。历史结构脱离共享计算器后仍可独立读取。"""
    atoms.calc = calc
    optimizer = BFGS(atoms, trajectory=None, logfile=None)
    converged = optimizer.run(fmax=fmax, steps=max_step)
    energy = float(atoms.get_potential_energy())
    # 收敛只看自由原子。轨迹要保存原始力，让 ASE 在读取时自行施加 FixAtoms。
    max_force = float(np.linalg.norm(atoms.get_forces(), axis=1).max())
    forces = atoms.get_forces(apply_constraint=False)
    atoms.calc = SinglePointCalculator(atoms, energy=energy, forces=forces)
    atoms.info.update(converged=bool(converged), steps=optimizer.nsteps, fmax=max_force)
    set_raw_score(atoms, -energy)  # ASE-GA 的 raw_score 越大越好，物理目标是最小化 E。
    return atoms


@dataclass(frozen=True)
class Candidate:
    """x 是弛豫前的提案，atoms 与 energy 是同一次弛豫后的快照。"""

    x: np.ndarray
    atoms: Atoms
    energy: float


@dataclass(frozen=True)
class Evaluation:
    """被拒绝的提案也要留痕，但没有可供算法选用的 candidate。"""

    status: str
    candidate: Candidate | None = None
    energy: float | None = None
    fmax: float | None = None
    steps: int | None = None
    converged: bool | None = None


class Evaluator:
    """对同一表面复用一个计算器。能量单位为 eV，力的单位为 eV/Å。"""

    def __init__(self, surface: Surface, cfg: dict):
        self.surface = surface
        self.relax = cfg["relax"]
        self.calc = get_calculator(cfg["calculator"])
        if isinstance(self.calc, EMT):
            symbols = (surface.slab + surface.adsorbate).get_chemical_symbols()
            unsupported = set(symbols) - parameters.keys()
            if unsupported:
                raise ValueError(f"EMT 不支持元素 {sorted(unsupported)}，请更换计算器")

    def evaluate(self, atoms: Atoms, x: np.ndarray, confid: str, operator: str) -> Evaluation:
        """检查候选结构并在副本上弛豫，原始坐标 x 用于重建起点。

        返回值的 status 记录处理结果。只有合格结构才有 candidate 可供算法选用。
        """
        reason = self.surface.invalid_reason(atoms)
        if reason:
            return Evaluation(reason)

        # 不捕获计算器配置错误或资源错误，否则可能把整批运行失败误报为搜索完成。
        trial = atoms.copy()
        # 轨迹里保留弛豫前的坐标向量，便于日后重建产生该局部极小值的起点。
        trial.info = {"confid": confid, "operator": operator, "proposal": x.tolist()}
        try:
            relax_one(trial, self.calc, self.relax["fmax"], self.relax["max_step"])
        except (FloatingPointError, np.linalg.LinAlgError):
            return Evaluation("numerical_error", converged=False)

        energy = float(trial.get_potential_energy())
        info = trial.info
        reason = self.surface.invalid_reason(trial)
        if (
            not np.isfinite(energy)
            or not np.isfinite(trial.get_forces(apply_constraint=False)).all()
        ):
            reason = "nonfinite_result"
        elif not info["converged"] and self.relax["require_converged"]:
            reason = "not_converged"
        candidate = None if reason else Candidate(x.copy(), trial, energy)
        return Evaluation(
            reason or "accepted", candidate, energy, info["fmax"], info["steps"], info["converged"]
        )
