"""用新的 EMT 计算器逐帧复核已保存的能量、受力、固定层和最低结构。"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from ase.calculators.emt import EMT
from ase.io import iread, read
from threadpoolctl import threadpool_limits


def check(condition, message):
    if not condition:
        raise ValueError(message)


def verify(root: Path):
    metadata = json.loads((root / "run.json").read_text(encoding="utf-8"))
    cfg = metadata["config"]
    check(cfg["calculator"]["name"] == "emt", "只可复核使用 EMT 的结果")
    if cfg["variable_cell"]["enabled"]:
        return verify_cells(root, metadata["chemical_potentials_eV"])
    raw = read(root / "initial.traj", index=":")
    template = raw[0]
    fixed = np.isin(template.get_tags(), cfg["surface"]["fixed_layers"])
    errors = []

    def verify_frame(atoms):
        check(np.array_equal(atoms.numbers, template.numbers), "元素或原子顺序改变")
        check(np.array_equal(atoms.cell, template.cell), "晶胞改变")
        check(np.array_equal(atoms.pbc, template.pbc), "周期性改变")
        indices = atoms.constraints[0].get_indices() if atoms.constraints else []
        check(np.array_equal(indices, np.flatnonzero(fixed)), "固定层约束改变")
        check(np.array_equal(atoms.positions[fixed], template.positions[fixed]), "固定层发生位移")
        energy, forces = atoms.get_potential_energy(), atoms.get_forces()
        fmax = np.linalg.norm(forces, axis=1).max()
        check(fmax <= cfg["relax"]["fmax"], "未达到力收敛阈值")
        check(abs(atoms.info["fmax"] - fmax) < 1e-9, "保存的最大力不符")
        # 复算在相同坐标上进行，避免再次弛豫改变构型。
        test = atoms.copy()
        test.calc = EMT()
        de = abs(test.get_potential_energy() - energy)
        df = np.abs(test.get_forces() - forces).max()
        check(de < 1e-9 and df < 1e-9, f"复算不一致，能量差 {de}，最大力分量差 {df}")
        errors.append((de, df))
        return energy

    starts = read(root / "initial_relaxed.traj", index=":")
    check(len(raw) == len(starts) == cfg["search"]["population"], "起点数量不符")
    baseline = min(map(verify_frame, starts))
    with (root / "summary.csv").open(encoding="utf-8") as stream:
        results = list(csv.DictReader(stream))
    check([row["algorithm"] for row in results] == cfg["search"]["algorithms"], "算法列表不符")

    for row in results:
        name = row["algorithm"]
        directory = root / name
        candidates = directory / "candidates.traj"
        minimum = baseline
        count = 0
        if candidates.exists():
            for atoms in iread(candidates):
                minimum = min(minimum, verify_frame(atoms))
                count += 1
        check(count == int(row["accepted"]), f"{name} 的合格候选数量不符")
        best = verify_frame(read(directory / "best.traj"))
        check(best == minimum == float(row["best_eV"]), f"{name} 的最低能量与汇总不符")
        print(f"{name:5} 已核验 {count} 个新候选和最低能量结构")

    de, df = np.max(errors, axis=0)
    print(f"共 {len(errors)} 帧，最大能量差 {de:.3g} eV，最大力分量差 {df:.3g} eV/Å")


def verify_cells(root: Path, mu: dict):
    """逐组复用单晶胞检查，再独立复算干净表面和各算法的跨晶胞排名。"""
    with (root / "cells.csv").open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    for directory in dict.fromkeys(row["directory"] for row in rows):
        verify(root / directory)
    minima = {}
    for row in rows:
        name = row["algorithm"]
        folder = root / row["directory"]
        clean = read(folder.parent / "clean.traj")
        atoms = read(folder / name / "best.traj")
        check(np.allclose(clean.cell, atoms.cell), "参考基底和候选晶胞不一致")
        energy = EMT().get_potential_energy(clean)
        check(abs(energy - float(row["clean_eV"])) < 1e-9, "基底能量不符")
        area = np.linalg.norm(np.cross(atoms.cell[0], atoms.cell[1]))
        reservoir = sum(mu[s] for s in atoms[len(clean) :].get_chemical_symbols())
        gamma = (atoms.get_potential_energy() - energy - reservoir) / area
        check(abs(gamma - float(row["gamma_eV_A2"])) < 1e-9, f"{name} 表面巨势不符")
        minima[name] = min(gamma, minima.get(name, gamma))
    for name, gamma in minima.items():
        best = read(root / name / "best.traj")
        check(abs(gamma - best.info["gamma_eV_A2"]) < 1e-9, f"{name} 排名不符")
    print(f"已核验 {len(rows)} 条表面巨势和 {len(minima)} 种算法的最优结构")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="包含 run.json 和 summary.csv 的结果目录")
    with threadpool_limits(limits=1, user_api="blas"):
        verify(parser.parse_args().root)
