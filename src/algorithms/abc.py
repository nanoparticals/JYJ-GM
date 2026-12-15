"""人工蜂群。雇佣蜂遍历蜜源，观察蜂偏向低能蜜源，侦察蜂替换停滞蜜源。"""

import numpy as np

from .base import Algorithm, Evaluate


class BeeColony(Algorithm):
    def __init__(self, initial, surface, cfg):
        super().__init__(initial, surface, cfg)
        self.trials = np.zeros(self.size, dtype=int)

    def _visit(self, i: int, phase: str, evaluate: Evaluate) -> None:
        other = self.rng.choice(np.delete(np.arange(self.size), i))
        x = self.population[i].x
        proposal = x + self.rng.uniform(-1, 1, x.size) * (x - self.population[other].x)
        improved = self.greedy(i, evaluate(proposal, phase))
        self.trials[i] = 0 if improved else self.trials[i] + 1

    def evolve(self, epoch: int, evaluate: Evaluate) -> None:
        for i in range(self.size):
            self._visit(i, "employed", evaluate)
        for _ in range(self.size):
            self._visit(self.choose_by_energy(), "onlooker", evaluate)
        for i in np.flatnonzero(self.trials >= self.cfg["abc"]["limit"]):
            trial = evaluate(self.rng.random(self.population[i].x.size), "scout")
            if trial is not None:
                self.population[i] = trial
                self.trials[i] = 0
