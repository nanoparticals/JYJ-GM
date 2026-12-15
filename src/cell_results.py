"""比较不同晶胞与组成的表面巨势，保留各算法的最优结构和覆盖度分布。"""

import json
from collections import Counter

import numpy as np
from ase.io import read, write
from ase.units import J, m

from .composition import coverage
from .results import append_row


def surface_score(cell, row, clean, counts, mu, relative):
    """固定晶胞内按总能量搜索，跨晶胞按单侧表面实际面积归一化。"""
    area = float(np.linalg.norm(np.cross(*clean.cell[:2])))
    reference = float(clean.get_potential_energy())
    reservoir = sum(n * value for n, value in zip(counts, mu.values(), strict=True))
    excess = row["best_eV"] - reference - reservoir
    gamma = excess / area
    return {
        **row,
        "matrix": json.dumps(cell.matrix),
        "area_ratio": cell.ratio,
        "area_A2": area,
        "composition": relative.name,
        "coverage": json.dumps(dict(zip(mu, coverage(counts, cell.ratio), strict=True))),
        "clean_eV": reference,
        "chemical_eV": reservoir,
        "excess_eV": excess,
        "excess_eV_per_1x1": excess / cell.ratio,
        "gamma_eV_A2": gamma,
        "gamma_J_m2": gamma * m**2 / J,
        "directory": relative.as_posix(),
    }


class CellResults:
    """各算法独立排名。选下一批组成时，使用相同覆盖度下所有算法的最低值。"""

    def __init__(self, root, mu):
        self.root = root
        self.mu = mu
        self.best = {}
        self.projected = {}
        self.totals = {}

    @property
    def history(self):
        return {key: row["gamma_eV_A2"] for key, row in self.projected.items()}

    def record(self, cell, counts, relative, clean, rows):
        key = coverage(counts, cell.ratio)
        for row in rows:
            name = row["algorithm"]
            entry = surface_score(cell, row, clean, counts, self.mu, relative)
            append_row(self.root / "cells.csv", entry)
            totals = self.totals.setdefault(name, Counter())
            totals.update(
                completed_states=1, total_relaxations=row["relaxations"], total_steps=row["steps"]
            )
            for table, index in ((self.best, name), (self.projected, key)):
                if index not in table or entry["gamma_eV_A2"] < table[index]["gamma_eV_A2"]:
                    table[index] = entry

    def finish(self) -> list[dict]:
        if not self.best:
            raise RuntimeError(f"没有合格的晶胞与组成，请检查 {self.root / 'skipped.csv'}")
        summary = []
        for name, row in self.best.items():
            summary.append({**row, **self.totals[name]})
            append_row(self.root / "summary.csv", summary[-1])
            atoms = read(self.root / row["directory"] / name / "best.traj")
            atoms.info.update(
                gamma_eV_A2=row["gamma_eV_A2"],
                area_ratio=row["area_ratio"],
                composition=row["composition"],
            )
            folder = self.root / name
            folder.mkdir()
            write(folder / "best.traj", atoms)
            write(folder / "best.extxyz", atoms)
        for key in sorted(self.projected):
            append_row(self.root / "coverage.csv", self.projected[key])
        return summary
