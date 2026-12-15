"""单个算法的评价记录。历史最优与算法的当前种群分开，允许粒子暂时升能。"""

from collections import Counter
from dataclasses import dataclass

import numpy as np

from evaluator import Candidate, Evaluation, Evaluator


@dataclass(frozen=True)
class Trial:
    """可直接写成 CSV 的单次提案，拒绝和缓存命中也各占一行。"""

    gen: int
    confid: str
    operator: str
    status: str
    energy: float | None
    fmax: float | None
    steps: int | None
    converged: bool | None
    source: str | None = None

    @classmethod
    def from_result(cls, gen, confid, operator, result: Evaluation):
        source = result.candidate.atoms.info["confid"] if result.candidate else None
        return cls(
            gen,
            confid,
            operator,
            result.status,
            result.energy,
            result.fmax,
            result.steps,
            result.converged,
            source,
        )


class SearchHistory:
    """每种算法有独立缓存和预算统计，只有共享起点不计入新增评价次数。"""

    def __init__(self, name: str, evaluator: Evaluator, initial: list[Candidate], limit=None):
        self.name = name
        self.evaluator = evaluator
        self.candidates = list(initial)
        self.best = min(initial, key=lambda c: c.energy)
        self.initial_energy = self.best.energy
        self.cache = {c.x.tobytes(): c for c in initial}
        self.trials = []
        self.offspring = []
        self.counts = Counter()
        self.curve = []
        self.gen = 0
        self.limit = limit
        self.cost_curve = [self._cost_row()]

    @property
    def budget_used(self) -> bool:
        return self.limit is not None and self.counts["relaxations"] >= self.limit

    def _cost_row(self) -> dict:
        return dict(
            algorithm=self.name,
            gen=self.gen,
            relaxations=self.counts["relaxations"],
            steps=self.counts["steps"],
            best_E=self.best.energy,
            delta_E=self.best.energy - self.initial_energy,
        )

    def start_epoch(self, epoch: int) -> None:
        self.gen = epoch
        self.trials.clear()
        self.offspring.clear()

    def evaluate(self, proposal: np.ndarray | None, operator: str) -> Candidate | None:
        """ASE 子代沿用其真实高度；其余算法限制在单位放置盒中。"""
        if self.budget_used:
            # 不再消费预算。允许策略完成本轮已有子代的选择与合并。
            return None
        confid = f"{self.name}_{self.gen:04d}_{len(self.trials) + 1:04d}"
        if proposal is None:
            result = Evaluation("operator_failed")
        elif not np.isfinite(proposal).all():
            result = Evaluation("nonfinite_proposal")
        else:
            x = proposal if self.name == "GA" else self.evaluator.surface.bound(proposal)
            key = x.tobytes()
            if key in self.cache:
                old = self.cache[key]
                result = Evaluation("cached", old, old.energy)
            else:
                atoms = self.evaluator.surface.decode(x)
                result = self.evaluator.evaluate(atoms, x, confid, operator)
                if result.candidate is not None:
                    candidate = result.candidate
                    self.cache[key] = candidate
                    self.candidates.append(candidate)
                    self.offspring.append(candidate)
                    if candidate.energy < self.best.energy:
                        self.best = candidate

        self.trials.append(Trial.from_result(self.gen, confid, operator, result))
        self.counts["proposals"] += 1
        self.counts["relaxations"] += int(result.converged is not None)
        self.counts["converged"] += int(bool(result.converged))
        self.counts["steps"] += result.steps or 0
        self.counts["rejected"] += int(result.candidate is None)
        self.counts["cached"] += int(result.status == "cached")
        self.counts["accepted"] += int(result.status == "accepted")
        if result.converged is not None:
            self.cost_curve.append(self._cost_row())
        return result.candidate

    def finish_epoch(self) -> dict:
        row = {
            "algorithm": self.name,
            "gen": self.gen,
            "best_E": self.best.energy,
            "delta_E": self.best.energy - self.initial_energy,
            "e_offspring": min((c.energy for c in self.offspring), default=None),
            "best_converged": self.best.atoms.info["converged"],
            "best_fmax": self.best.atoms.info["fmax"],
        }
        for key in (
            "proposals",
            "relaxations",
            "steps",
            "converged",
            "accepted",
            "rejected",
            "cached",
        ):
            row[key] = self.counts[key]
        self.curve.append(row)
        return row
