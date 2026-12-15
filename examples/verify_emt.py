"""独立复核完整 EMT 结果目录。只读文件，不做新一轮弛豫。"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from ase.calculators.emt import EMT
from ase.io import iread, read
from ase_ga import get_raw_score
from threadpoolctl import threadpool_limits


def check(condition, message):
    if not condition:
        raise ValueError(message)


def verify(root: Path):
    cfg = json.loads((root / "run.json").read_text(encoding="utf-8"))["config"]
    check(cfg["calculator"]["name"].lower() == "emt", "只能用 EMT 复核原先采用 EMT 的计算")
    with (root / "summary.csv").open(encoding="utf-8") as stream:
        results = list(csv.DictReader(stream))
    starts = read(root / "pop_init.traj", index=":")
    template = starts[0]
    fixed = np.isin(template.get_tags(), cfg["slab"]["fix_tag_list"])
    check([row["algorithm"] for row in results] == cfg["search"]["algorithms"], "算法列表不符")

    frames = 0
    energy_error = force_error = 0.0
    for row in results:
        name = row["algorithm"]
        directory = root / name if len(results) > 1 else root
        best = read(directory / "best.traj")
        check(best.get_potential_energy() == float(row["best_E"]), f"{name} 最低能量与汇总不符")
        last_energy = -np.inf
        count = 0
        for atoms in iread(directory / "all_candidates.traj"):
            ident = f"{name} / {atoms.info['confid']}"
            check(np.array_equal(atoms.numbers, template.numbers), f"{ident} 元素序列改变")
            check(np.array_equal(atoms.cell, template.cell), f"{ident} 晶胞改变")
            check(np.array_equal(atoms.pbc, template.pbc), f"{ident} 周期性改变")
            indices = atoms.constraints[0].get_indices() if atoms.constraints else []
            check(np.array_equal(indices, np.flatnonzero(fixed)), f"{ident} 固定层约束改变")
            check(
                np.array_equal(atoms.positions[fixed], template.positions[fixed]),
                f"{ident} 固定层发生位移",
            )

            energy, forces = atoms.get_potential_energy(), atoms.get_forces()
            check(energy >= last_energy, f"{ident} 轨迹未按能量升序排列")
            check(energy == -get_raw_score(atoms), f"{ident} raw_score 不符")
            if count == 0:
                check(
                    atoms == best and energy == best.get_potential_energy(),
                    f"{ident} 首帧与最低能量结构不符",
                )
            if cfg["relax"]["require_converged"]:
                fmax = np.linalg.norm(forces, axis=1).max()
                check(
                    atoms.info["converged"] and fmax <= cfg["relax"]["fmax"],
                    f"{ident} 未达到收敛精度",
                )

            # 换全新的计算器在同样的坐标上计算，不能再次弛豫，否则比较的就不是同一帧。
            atoms.calc = EMT()
            de = abs(atoms.get_potential_energy() - energy)
            df = np.abs(atoms.get_forces() - forces).max()
            check(de < 1e-9 and df < 1e-9, f"{ident} 复算不一致，能量差 {de}，最大力分量差 {df}")
            energy_error, force_error = max(energy_error, de), max(force_error, df)
            count += 1
            last_energy = energy
        check(count == len(starts) + int(row["accepted"]), f"{name} 轨迹帧数与汇总不符")
        frames += count
        print(f"{name:5} 已核验 {count} 帧")
    print(f"共 {frames} 帧，最大能量差 {energy_error:.3g} eV，最大力分量差 {force_error:.3g} eV/Å")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="包含 run.json 和 summary.csv 的结果目录")
    with threadpool_limits(limits=1, user_api="blas"):
        verify(parser.parse_args().root)
