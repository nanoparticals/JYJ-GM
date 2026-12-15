"""综合学习粒子群 CLPSO。每个维度都可向不同粒子的历史最优位置学习。"""

import numpy as np

from .base import Algorithm, Evaluate


class LearningPSO(Algorithm):
    def __init__(self, initial, surface, cfg):
        super().__init__(initial, surface, cfg)
        self.personal_best = list(initial)
        shape = (self.size, initial[0].x.size)
        self.velocity = self.rng.uniform(-0.5, 0.5, shape)
        self.stalled = np.zeros(self.size, dtype=int)
        self.teachers = [self._teachers(i) for i in range(self.size)]

    def _teachers(self, i: int) -> np.ndarray:
        """逐维选择学习对象。概率随粒子编号变化，群体中同时保留探索与利用。"""
        dimensions = self.velocity.shape[1]
        probability = 0.05 + 0.45 * np.expm1(10 * i / (self.size - 1)) / np.expm1(10)
        external = self.rng.random(dimensions) < probability
        if not external.any():
            external[self.rng.integers(dimensions)] = True
        teachers = np.full(dimensions, i)
        others = np.delete(np.arange(self.size), i)
        for j in np.flatnonzero(external):
            a, b = self.rng.choice(others, 2, replace=False)
            teachers[j] = a if self.personal_best[a].energy < self.personal_best[b].energy else b
        return teachers

    def evolve(self, epoch: int, evaluate: Evaluate) -> None:
        params = self.cfg["pso"]
        fraction = (epoch - 1) / self.epochs
        inertia = params["inertia_max"] * (1 - fraction) + params["inertia_min"] * fraction
        for i, particle in enumerate(self.population):
            if self.stalled[i] >= params["refresh"]:
                self.teachers[i] = self._teachers(i)
                self.stalled[i] = 0
            guide = np.array([self.personal_best[k].x[j] for j, k in enumerate(self.teachers[i])])
            learning = params["learning"] * self.rng.random(guide.size) * (guide - particle.x)
            self.velocity[i] = np.clip(inertia * self.velocity[i] + learning, -0.5, 0.5)
            trial = evaluate(particle.x + self.velocity[i], "comprehensive_learning")
            self.stalled[i] += 1
            if trial is not None:
                # 当前位置允许升能，而历史最优只能改善。两者混用会使粒子失去探索能力。
                self.population[i] = trial
                if trial.energy < self.personal_best[i].energy:
                    self.personal_best[i] = trial
                    self.stalled[i] = 0
