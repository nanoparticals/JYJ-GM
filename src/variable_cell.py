"""ASOP 外层搜索。按晶胞和组成分配同一套全局算法。"""

from dataclasses import dataclass
from pathlib import Path

from ase.io import write

from .algorithms import build_optimizers
from .calculators import get_calculator
from .cell_results import CellResults
from .composition import chemical_potentials, compositions, elements, select_compositions
from .evaluator import Evaluator
from .lattice import area_ratio, cell_matrices
from .results import append_row, run_metadata, save_run
from .surface import NoInitialPool, Surface


@dataclass
class Cell:
    matrix: list
    grid: list[tuple[int, ...]]
    top_k: int | None
    search: dict

    @property
    def ratio(self):
        return area_ratio(self.matrix)

    @property
    def name(self):
        # 边长相同的不同取向也有独立路径。
        indices = "_".join(str(i) for row in self.matrix for i in row)
        return f"A{self.ratio:02d}_{indices}"

    @property
    def n_states(self):
        return min(len(self.grid), self.top_k or len(self.grid))

    def path(self, symbols, counts):
        formula = "".join(f"{s}{n}" for s, n in zip(symbols, counts, strict=True))
        return Path("cells") / self.name / formula


def _budget(search: dict, ratio: int) -> dict:
    """补充材料表 S1 的分段预算。命令行和配置中指定的整数优先。"""
    settings = search.copy()
    if settings["population"] == "auto":
        settings["population"] = 20 if ratio <= 9 else 50
    if settings["epochs"] == "auto":
        settings["epochs"] = next(
            n for limit, n in [(6, 10), (12, 20), (24, 100), (float("inf"), 200)] if ratio <= limit
        )
    return settings


def plan_cells(cfg: dict) -> list[Cell]:
    """首个面积倍率扫描全部组成，后续按 top_k 选点。预览只需配置文件。"""
    if not cfg["variable_cell"]["enabled"]:
        raise ValueError("--plan 需要设置 variable_cell.enabled 为 true")
    plan, grids, checked = [], {}, set()
    for matrix in cell_matrices(cfg):
        ratio = area_ratio(matrix)
        search = _budget(cfg["search"], ratio)
        budget = (search["population"], search["epochs"])
        if budget not in checked:
            build_optimizers(dict(cfg, search=search))
            checked.add(budget)
        if ratio not in grids:
            grids[ratio] = compositions(cfg, ratio)
        k = cfg["variable_cell"]["top_k"] if plan and ratio != plan[0].ratio else None
        plan.append(Cell(matrix, grids[ratio], k, search))
    return plan


def print_plan(cfg: dict):
    plan = plan_cells(cfg)
    print("面积倍率  矩阵 H                  组成数  种群  轮数")
    total = 0
    for cell in plan:
        pop, epochs = cell.search["population"], cell.search["epochs"]
        print(f"{cell.ratio:8}  {str(cell.matrix):22}  {cell.n_states:5} {pop:5} {epochs:5}")
        total += cell.n_states * pop * epochs
    states = sum(cell.n_states for cell in plan)
    print(
        f"{len(plan)} 个晶胞，{states} 个晶胞与组成组合，{len(cfg['search']['algorithms'])} 种算法"
    )
    print(f"各组合的种群数 × 轮数之和 {total:,}，每种算法单独计")
    if limit := cfg["search"]["max_relaxations"]:
        print(f"每种算法最多新增 {states * limit:,} 次弛豫，不计共享起点与干净基底")


def _state_config(cfg, cell, counts, path):
    """记录实际的矩阵、活性原子顺序和预算，供内层优化和单独复算使用。"""
    adsorbates = cfg["surface"]["adsorbates"]
    if cfg["variable_cell"]["counts"] is not None:
        adsorbates = [s for s, n in zip(elements(cfg), counts, strict=True) for _ in range(n)]
    return {
        **cfg,
        "surface": dict(cfg["surface"], matrix=cell.matrix, adsorbates=adsorbates),
        "variable_cell": dict(cfg["variable_cell"], enabled=False),
        "search": cell.search,
        "output": dict(cfg["output"], directory=str(path)),
    }


def _replay(plan, symbols, initial):
    """重放时沿用原来的组成和坐标，避免更换算法后重新预测出另一批组成。"""
    root = Path(initial)
    if not (root / "cells").is_dir():
        raise ValueError("可变晶胞的 --initial 需要包含 cells/ 的结果目录")
    selected = {}
    for cell in plan:
        counts = [n for n in cell.grid if (root / cell.path(symbols, n) / "initial.traj").is_file()]
        if len(counts) != cell.n_states:
            raise ValueError(f"{cell.name} 需要 {cell.n_states} 组起点，找到 {len(counts)} 组")
        selected[cell.name] = counts
    return selected


def search_cells(cfg, initial, run_state):
    """每个超胞只算一次干净基底，每个组成复用同一套单晶胞搜索流程。"""
    root = Path(cfg["output"]["directory"])
    plan = plan_cells(cfg)
    symbols = elements(cfg)
    replay = _replay(plan, symbols, initial) if initial is not None else None

    # 用全部待搜索的元素预检模型。多个晶胞共享计算器，各自独立弛豫基底。
    seed = cfg["search"]["seed"]
    template = dict(cfg["surface"], adsorbates=list(symbols))
    first = Surface(dict(template, matrix=plan[0].matrix), seed)
    calc = get_calculator(cfg["calculator"], first)
    mu = chemical_potentials(cfg, calc)
    metadata = run_metadata(cfg)
    root.mkdir(parents=True, exist_ok=True)
    save_run(root, cfg, initial, metadata, chemical_potentials=mu)

    results = CellResults(root, mu)
    for cell in plan:
        print(f"[晶胞] {cell.name}，计划搜索 {cell.n_states} 个组成", flush=True)
        base = first if cell is plan[0] else Surface(dict(template, matrix=cell.matrix), seed)
        clean = Evaluator(base, cfg, calc=calc).relax_slab()
        if clean.atoms is None:
            raise RuntimeError(f"{cell.name} 的干净基底弛豫失败，状态 {clean.status}")
        folder = root / "cells" / cell.name
        folder.mkdir(parents=True)
        write(folder / "clean.traj", clean.atoms)
        if replay is not None:
            selected = replay[cell.name]
        else:
            selected = select_compositions(
                cell.grid,
                cell.ratio,
                cell.top_k,
                results.history,
                cfg["variable_cell"]["exploration"],
            )
        for counts in selected:
            relative = cell.path(symbols, counts)
            state = _state_config(cfg, cell, counts, root / relative)
            start = Path(initial) / relative / "initial.traj" if replay is not None else None
            surface = Surface(state["surface"], seed, slab=base.slab)
            evaluator = Evaluator(surface, state, calc=calc)
            try:
                rows = run_state(state, start, evaluator, metadata)
            except NoInitialPool as exc:
                if replay is not None:
                    raise
                append_row(
                    root / "skipped.csv", {"directory": relative.as_posix(), "reason": str(exc)}
                )
                continue
            results.record(cell, counts, relative, clean.atoms, rows)
    return results.finish()
