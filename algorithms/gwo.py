"""灰狼及改进灰狼共用三个领袖的位置更新式，区别在于搜索范围如何衰减。"""

import numpy as np

from .base import Algorithm, Evaluate


class GreyWolf(Algorithm):
    def coefficients(self, progress: float) -> np.ndarray:
        return np.full(3, 2 * (1 - progress))

    def _center(self, leaders: np.ndarray) -> np.ndarray:
        """若三者的几何中心会令原子重叠，向已知可行的首领逐次折半回退。"""
        center = leaders.mean(axis=0)
        for _ in range(4):
            trial = self.surface.decode(self.surface.bound(center))
            if self.surface.invalid_reason(trial) is None:
                return center
            center = (center + leaders[0]) / 2
        return leaders[0]

    def evolve(self, epoch: int, evaluate: Evaluate) -> None:
        alpha, beta, delta = self.ranked[:3]
        align = self.surface.align
        leaders = np.stack([alpha.x, align(beta.x, alpha.x), align(delta.x, alpha.x)])
        center = self._center(leaders)
        # 用轮首进度，末轮仍有探索能力，避免 A 全为 0 时所有狼生成同一结构。
        a = self.coefficients((epoch - 1) / self.epochs)[:, None]
        for i, wolf in enumerate(self.population):
            attraction = a * self.rng.uniform(-1, 1, leaders.shape)
            position = align(wolf.x, alpha.x)
            distance = np.abs(self.rng.uniform(0, 2, leaders.shape) * leaders - position)
            proposal = center - (attraction * distance).mean(axis=0)
            self.greedy(i, evaluate(proposal, "three_leaders"))


class ImprovedGreyWolf(GreyWolf):
    def coefficients(self, progress: float) -> np.ndarray:
        # 首领和第三名按二次、三次幂控制指数衰减，第二名取二者均值。
        params = self.cfg["igwo"]
        start = params["a_max"]
        ratio = params["a_min"] / start
        alpha = start * ratio ** (progress**2)
        delta = start * ratio ** (progress**3)
        return np.array([alpha, (alpha + delta) / 2, delta])
