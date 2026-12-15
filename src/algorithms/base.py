"""搜索策略只管生成坐标和更新种群，BFGS、日志和文件操作由外层负责。"""

from abc import ABC, abstractmethod
from collections.abc import Callable

import numpy as np

from evaluator import Candidate
from struct_gen import Surface

# 提案被拒绝时返回 None。所有算法都只用真实的物理能量排序。
Evaluate = Callable[[np.ndarray | None, str], Candidate | None]


class Algorithm(ABC):
    def __init__(self, initial: list[Candidate], surface: Surface, cfg: dict):
        self.population = list(initial)
        self.size = len(initial)
        self.surface = surface
        self.cfg = cfg
        self.rng = np.random.default_rng(cfg["search"]["seed"])
        self.epochs = cfg["search"]["epochs"]

    @abstractmethod
    def evolve(self, epoch: int, evaluate: Evaluate) -> None:
        """完成一轮。epoch 从 1 开始，初始种群为第 0 轮。"""

    @property
    def ranked(self) -> list[Candidate]:
        return sorted(self.population, key=lambda c: c.energy)

    def greedy(self, i: int, trial: Candidate | None) -> bool:
        """只在新个体有效且降低能量时，替换第 i 个个体。"""
        if trial is not None and trial.energy < self.population[i].energy:
            self.population[i] = trial
            return True
        return False

    def select_low_energy(self, children: list[Candidate]) -> None:
        """合并父子代，保留低能的不同提案，避免重复的最优向量迅速占满种群。"""
        # 缓存命中的结构保留原始编号，按编号去重不需要近似比较浮点数。
        unique = {c.atoms.info["confid"]: c for c in self.population + children}
        self.population = sorted(unique.values(), key=lambda c: c.energy)[: self.size]

    def choose_by_energy(self) -> int:
        """按能量差做轮盘赌。平移能量零点不影响概率，等能时均匀抽样。"""
        energies = np.array([c.energy for c in self.population])
        weights = energies.max() - energies
        p = weights / weights.sum() if weights.sum() else None
        return int(self.rng.choice(len(energies), p=p))
