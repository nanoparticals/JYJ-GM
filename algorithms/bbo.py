"""生物地理学优化。较差栖息地更容易迁入优良栖息地的坐标分量。"""

import numpy as np

from .base import Algorithm, Evaluate


class Biogeography(Algorithm):
    def evolve(self, epoch: int, evaluate: Evaluate) -> None:
        params = self.cfg["bbo"]
        self.population = self.ranked
        elites = self.population[: params["elites"]]
        children = []
        for rank, habitat in enumerate(self.population, start=1):
            donor = self.population[self.choose_by_energy()]
            migrate = self.rng.random(habitat.x.size) < rank / (self.size + 1)
            x = np.where(migrate, donor.x, habitat.x)
            mutate = self.rng.random(x.size) < params["mutation_probability"]
            x[mutate] = self.rng.random(mutate.sum())
            children.append(evaluate(x, "migration"))
        # 精英和迁入者可能指向同一个候选（例如所有分量都继承自精英）。
        # 先按编号去重，再按能量选择；空位用上一轮的其他栖息地补齐。
        pool = [
            child if child is not None else old
            for old, child in zip(self.population, children, strict=True)
        ]
        ranked = sorted(elites + pool, key=lambda c: c.energy)
        unique = {c.atoms.info["confid"]: c for c in ranked + self.population}
        self.population = list(unique.values())[: self.size]
