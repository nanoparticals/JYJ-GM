"""多宇宙优化。通过白洞交换坐标，通过虫洞在历史最优附近搜索。"""

import numpy as np

from .base import Algorithm, Evaluate


class MultiVerse(Algorithm):
    def evolve(self, epoch: int, evaluate: Evaluate) -> None:
        params = self.cfg["mvo"]
        best = self.ranked[0].x
        t = (epoch - 1) / self.epochs
        probability = params["wep_min"] + t * (params["wep_max"] - params["wep_min"])
        distance = 1 - t ** (1 / 6)
        energies = np.array([c.energy for c in self.population])
        # 能量越高越需要接收新分量；支持负能量和整群等能两种情况。
        rates = (
            (energies - energies.min()) / np.ptp(energies)
            if np.ptp(energies)
            else np.full(self.size, 0.5)
        )
        for i, universe in enumerate(self.population):
            x = universe.x.copy()
            for j in np.flatnonzero(self.rng.random(x.size) < rates[i]):
                x[j] = self.population[self.choose_by_energy()].x[j]
            tunnel = self.rng.random(x.size) < probability
            x[tunnel] = best[tunnel] + distance * self.rng.uniform(-1, 1, tunnel.sum())
            self.greedy(i, evaluate(x, "white_hole_wormhole"))
