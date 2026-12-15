"""结果持久化。统一保存能量、计算成本、可回读的 ASE 轨迹及对比曲线。"""

import csv
import json
from dataclasses import asdict
from importlib.metadata import version
from pathlib import Path

from ase.io import write

from .history import SearchHistory


def write_csv(path: Path, rows: list[dict], *, append=False):
    if not rows:
        return
    header = not append or not path.exists()
    with path.open("a" if append else "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        if header:
            writer.writeheader()
        writer.writerows(rows)


def check_output_dir(cfg: dict, initial_path=None) -> Path:
    """计算前检查输入和输出。允许复用目录内已有的 pop_init.traj，保护其他文件。"""
    root = Path(cfg["io"]["outdir"])
    if root.exists() and not root.is_dir():
        raise NotADirectoryError(f"结果路径 {root} 需要是目录")
    existing = set(root.iterdir()) if root.exists() else set()
    if (
        initial_path is not None
        and Path(initial_path).resolve() == (root / "pop_init.traj").resolve()
    ):
        existing.discard(root / "pop_init.traj")
    if existing:
        raise FileExistsError(f"结果目录 {root} 非空，请用 --out 指定新目录以免混入旧结果")
    if initial_path is not None and not Path(initial_path).is_file():
        raise FileNotFoundError(f"找不到初始轨迹 {initial_path}")
    if initial_path is None and Path(cfg["io"]["pop_init_traj"]).exists():
        raise FileExistsError("初始轨迹已存在，请用 --initial 复用，或用 --out 指定新目录")
    return root


def save_initial(root: Path, cfg: dict, raw, initial, initial_path=None):
    """分别保存入选起点的原始结构和弛豫结果。两条轨迹按帧一一对应。"""
    target = root / "pop_init.traj"
    if initial_path is not None and Path(initial_path).resolve() == target.resolve():
        # 输入轨迹恰好在结果目录里时也不覆盖用户原文件。
        target = root / "accepted_init.traj"
    write(target, raw)
    write(root / "initial_relaxed.traj", [c.atoms for c in initial])
    if initial_path is None:
        original_path = Path(cfg["io"]["pop_init_traj"])
        if original_path.resolve() != (root / "pop_init.traj").resolve():
            original_path.parent.mkdir(parents=True, exist_ok=True)
            write(original_path, raw, format="traj")


def save_metadata(root, cfg, initial_path):
    root.mkdir(parents=True, exist_ok=True)
    packages = ["ase", "ase-ga", "numpy", "scipy", "PyYAML"]
    if cfg["calculator"]["name"].lower() == "mace":
        packages += ["mace-torch", "torch"]
    data = {
        "config": cfg,
        "versions": {name: version(name) for name in packages},
        "initial_source": str(initial_path) if initial_path else "StartGenerator",
    }
    (root / "run.json").write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")


def save_epoch(path: Path, history: SearchHistory, population, save_generations: bool):
    """每轮结束立即落盘，长计算期间也能查看当前最低结构和日志。"""
    row = history.curve[-1]
    gen = history.gen
    write_csv(path / "evaluations.csv", [asdict(t) for t in history.trials], append=True)
    # 与原代码一致，energy.log 只保留三列。e_offspring 是本轮新接受者的最低能量。
    with (path / "energy.log").open("a", encoding="utf-8") as log:
        if gen == 0:
            log.write("gen,best_E,e_offspring\n")
        e = row["e_offspring"] if row["e_offspring"] is not None else float("nan")
        log.write(f"{gen},{row['best_E']:.10f},{e:.10f}\n")
    if save_generations:
        write(path / f"opt_{gen:03d}.traj", [c.atoms for c in population])
        if history.offspring:
            write(path / f"gen_{gen:03d}.traj", [c.atoms for c in history.offspring])
    if gen == 0 or history.curve[-2]["best_E"] > row["best_E"]:
        write(path / "best.traj", history.best.atoms)
    print(
        f"[{history.name} {gen:03d}] 最低 {row['best_E']:.6f} eV，"
        f"新增提案 {row['proposals']}，弛豫 {row['relaxations']}，接受 {row['accepted']}",
        flush=True,
    )


def save_final(path: Path, history: SearchHistory):
    ordered = sorted(history.candidates, key=lambda c: c.energy)
    write(path / "all_candidates.traj", [c.atoms for c in ordered])
    write(path / "best.extxyz", history.best.atoms, format="extxyz")
    if not history.best.atoms.info["converged"]:
        print(f"注意：{history.name} 最低能量结构尚未收敛，请增加 relax.max_step 后复核。")


def save_comparison(root: Path, curves, costs, plot: bool):
    write_csv(root / "curves.csv", [row for curve in curves for row in curve])
    write_csv(root / "relaxations.csv", [row for curve in costs for row in curve])
    write_csv(root / "summary.csv", [curve[-1] for curve in curves])
    if plot:
        from .plotting import plot_curves

        plot_curves(root / "convergence.png", curves, costs)
