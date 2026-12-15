"""鲸鱼优化。随机切换包围、寻找新目标和螺旋接近三种行为。"""

import numpy as np

from .base import Algorithm, Evaluate


class Whale(Algorithm):
    def evolve(self, epoch: int, evaluate: Evaluate) -> None:
        best = self.ranked[0].x
        a = 2 * (1 - (epoch - 1) / self.epochs)
        for i, whale in enumerate(self.population):
            r = self.rng.random()
            attraction = a * (2 * r - 1)
            if self.rng.random() < 0.5:
                # 较大的系数切换到随机目标，扩大搜索范围。
                explore = abs(attraction) >= 1
                target = self.rng.random(best.size) if explore else best
                x = target - attraction * np.abs(2 * r * target - whale.x)
                operation = "explore" if explore else "encircle"
            else:
                angle = self.rng.uniform(-1, 1)
                x = best + np.abs(best - whale.x) * np.exp(angle) * np.cos(2 * np.pi * angle)
                operation = "spiral"
            self.greedy(i, evaluate(x, operation))
