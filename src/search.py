"""共享初始结构，逐个运行上游求解器。这里没有针对某个算法的演化分支。"""

import warnings
from pathlib import Path

import numpy as np
from ase.io import write
from mealpy import FloatVar, Problem
from mealpy.utils.termination import Termination
from threadpoolctl import threadpool_limits

from .algorithms import build_optimizers
from .evaluator import Evaluator
from .results import RunLog, append_row, measurements, plot_curves, run_metadata, save_run
from .surface import NoInitialPool, Surface
from .variable_cell import search_cells

# 无效结构只能参与优化器内部的排序。使用有限数以免轮盘赌归一化出现 inf/inf。
PENALTY = 1e30


def prepare_initial(evaluator: Evaluator, size: int, root: Path, path=None) -> list:
    """保存按帧对应的原始起点和弛豫结果。每个合格起点在整次比较中只计算一次。"""
    surface = evaluator.surface
    raw, relaxed = [], []
    for atoms in surface.initial_candidates(size, path):
        result = evaluator.relax(atoms, surface.encode(atoms))
        append_row(root / "initial.csv", measurements(result))
        if result.atoms is not None:
            raw.append(atoms)
            relaxed.append(result.atoms)
            print(f"[共享起点 {len(raw)}/{size}] {result.energy:.6f} eV", flush=True)
        if len(raw) == size:
            break
    if len(raw) != size:
        raise NoInitialPool(
            f"仅 {len(raw)}/{size} 个起点合格，请检查 {root / 'initial.csv'} 和 relax.steps"
        )
    write(root / "initial.traj", raw)
    write(root / "initial_relaxed.traj", relaxed)
    return relaxed


class SurfaceProblem(Problem):
    """搜索变量是弛豫前的坐标，目标是对应该起点的弛豫后总能量。"""

    def __init__(self, evaluator, initial, log, limit):
        self.evaluator = evaluator
        self.log = log
        self.limit = limit
        self.starts = np.array([a.info["proposal"] for a in initial])
        self.cache = {
            x.tobytes(): a.get_potential_energy() for x, a in zip(self.starts, initial, strict=True)
        }
        dims = self.starts.shape[1]
        bounds = FloatVar(lb=np.zeros(dims), ub=np.ones(dims))
        super().__init__(bounds=bounds, minmax="min", log_to=None, obj_weights=[1.0])

    @property
    def exhausted(self):
        return self.limit is not None and self.log.relaxations >= self.limit

    def correct_solution(self, x):
        return self.evaluator.surface.correct(x)

    def obj_func(self, x):
        # solve 会先访问起点。直接使用已有能量，后续重复提案也不重复弛豫。
        key = x.tobytes()
        if key in self.cache:
            return self.cache[key]
        if self.exhausted:
            return PENALTY
        result = self.evaluator.relax(self.evaluator.surface.decode(x), x)
        self.log.record(result)
        energy = result.energy if result.atoms is not None else PENALTY
        self.cache[key] = energy
        return energy

    def solve(self, model, seed: int):
        """每次交给上游一份独立的初始坐标，所有算法按同样的方式求解。"""
        # 种群完全重合时，MEALPY 3.0.3 在计算探索度时会出现 0/0。
        # 精确限制到该统计行，保留演化、能量和力计算中的所有数值警告。
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore",
                "invalid value encountered in divide",
                RuntimeWarning,
                module=r"^mealpy\.optimizer$",
                lineno=287,
            )
            model.solve(
                self,
                starting_solutions=self.starts.copy(),
                seed=seed,
                termination=Checkpoint(self, model.epoch),
            )


class Checkpoint(Termination):
    """MEALPY 在每轮末尾调用此接口。轮内由目标函数逐次检查预算，杜绝超支。"""

    def __init__(self, problem, epochs):
        super().__init__(max_epoch=epochs)
        self.problem = problem

    def should_terminate(self, current_epoch, current_fe, current_time, current_threshold):
        self.problem.log.checkpoint(current_epoch)
        return self.problem.exhausted


def run_search(cfg: dict, initial=None) -> list[dict]:
    """固定晶胞与可变晶胞共用同一套起点、优化器和评价流程。"""
    root = Path(cfg["output"]["directory"])
    if root.exists() and (not root.is_dir() or any(root.iterdir())):
        raise FileExistsError(f"结果目录 {root} 非空，请用 --out 指定新目录")
    if initial is not None and not Path(initial).exists():
        raise FileNotFoundError(f"找不到初始轨迹 {initial}")
    # BFGS 反复分解小矩阵，只在本次计算中限制 BLAS 线程。
    with threadpool_limits(limits=1, user_api="blas"):
        if cfg["variable_cell"]["enabled"]:
            return search_cells(cfg, initial, run_state)
        if initial is not None and not Path(initial).is_file():
            raise ValueError("固定晶胞的 --initial 需要 initial.traj 文件")
        evaluator = Evaluator(Surface(cfg["surface"], cfg["search"]["seed"]), cfg)
        return run_state(cfg, initial, evaluator, run_metadata(cfg))


def run_state(cfg, initial, evaluator, metadata) -> list[dict]:
    """在给定的晶胞、组成和计算器下比较各算法，每个算法使用独立的缓存。"""
    root = Path(cfg["output"]["directory"])
    search = cfg["search"]
    models = build_optimizers(cfg)
    root.mkdir(parents=True, exist_ok=True)
    save_run(root, cfg, initial, metadata)
    runs = []
    starts = prepare_initial(evaluator, search["population"], root, initial)
    for name, model in models.items():
        log = RunLog(root, name, starts)
        problem = SurfaceProblem(evaluator, starts, log, search["max_relaxations"])
        problem.solve(model, search["seed"])
        append_row(root / "summary.csv", log.history[-1])
        runs.append(log)

    if cfg["output"]["plot"]:
        plot_curves(root / "convergence.png", runs)
    return [run.history[-1] for run in runs]
