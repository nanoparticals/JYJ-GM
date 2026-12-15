"""结果持久化。统一保存能量、计算成本、可回读的 ASE 轨迹及对比曲线。"""

import csv
import json
from dataclasses import asdict
from importlib.metadata import version
from pathlib import Path

from ase.io import write

from history import SearchHistory


def write_csv(path: Path, rows: list[dict], *, append=False):
    if not rows:
        return
    header = not append or not path.exists()
    with path.open("a" if append else "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        if header:
            writer.writeheader()
        writer.writerows(rows)


def save_metadata(root, cfg, initial_path):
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
        from plotting import plot_curves

        plot_curves(root / "convergence.png", curves, costs)
