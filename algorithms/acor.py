"""连续蚁群 ACOR。把低能结构存入档案，从按排名加权的高斯混合分布采样。"""

import numpy as np

from .base import Algorithm, Evaluate


class ContinuousAntColony(Algorithm):
    def evolve(self, epoch: int, evaluate: Evaluate) -> None:
        params = self.cfg["acor"]
        means = np.stack([c.x for c in self.ranked])
        ranks = np.arange(self.size)
        weights = np.exp(-0.5 * (ranks / (params["q"] * self.size)) ** 2)
        probabilities = weights / weights.sum()
        # 各维标准差来自当前档案中的平均绝对距离。逐行计算避免构建 N×N×D 数组。
        sigmas = np.array([np.abs(means - x).sum(axis=0) for x in means])
        sigmas *= params["zeta"] / (self.size - 1)
        dimensions = np.arange(means.shape[1])
        children = []
        for _ in range(params["samples"]):
            rows = self.rng.choice(self.size, dimensions.size, p=probabilities)
            x = self.rng.normal(means[rows, dimensions], sigmas[rows, dimensions])
            child = evaluate(x, "gaussian_archive")
            if child is not None:
                children.append(child)
        self.select_low_energy(children)
