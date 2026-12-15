"""和声搜索，采用 HASGO 的 DevHS 思路，在每一维分别决定记忆和微调。"""

from .base import Algorithm, Evaluate


class HarmonySearch(Algorithm):
    def evolve(self, epoch: int, evaluate: Evaluate) -> None:
        params = self.cfg["hs"]
        best = self.ranked[0].x
        width = params["bandwidth"] * params["damping"] ** (epoch - 1)
        children = []
        for _ in range(self.size):
            # 先在整个放置盒采样，再以 memory_rate 的概率继承最优和声的各维。
            x = self.rng.random(best.size)
            shift = self.rng.choice([-1, 1]) * width * self.rng.normal(0.5, 1 / 6)
            remembered = self.rng.random(best.size) < params["memory_rate"]
            x[remembered] = best[remembered]
            x[self.rng.random(best.size) < params["pitch_rate"]] += shift
            child = evaluate(x, "harmony")
            if child is not None:
                children.append(child)
        self.select_low_energy(children)
