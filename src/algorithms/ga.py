"""结构遗传算法。使用 ASE-GA 的切割拼接、镜像、扰动、置换和结构比较器。"""

import numpy as np
from ase_ga.cutandsplicepairing import CutAndSplicePairing
from ase_ga.offspring_creator import OperationSelector
from ase_ga.standard_comparators import InteratomicDistanceComparator
from ase_ga.standardmutations import MirrorMutation, PermutationMutation, RattleMutation

from .base import Algorithm, Evaluate


class GeneticAlgorithm(Algorithm):
    def __init__(self, initial, surface, cfg):
        super().__init__(initial, surface, cfg)
        n, blmin = surface.n_top, surface.blmin
        rng = np.random.RandomState(cfg["search"]["seed"])
        self.comparator = InteratomicDistanceComparator(n_top=n, **cfg["comparator"])
        self.pairing = CutAndSplicePairing(surface.slab, n, blmin, rng=rng)
        self.rattle = RattleMutation(blmin, n, rng=rng)
        operations = [MirrorMutation(blmin, n, rng=rng), self.rattle]
        # 单元素团簇没有可互换的异种原子，ASE 的置换算子对此会触发断言。
        if len(set(surface.species)) > 1:
            operations.append(PermutationMutation(n, blmin=blmin, rng=rng))
        self.mutations = OperationSelector([1.0] * len(operations), operations, rng=rng)
        self._keep_distinct()

    def _keep_distinct(self):
        """从低能到高能筛选。相似结构只留低能者，原始记录仍会写入轨迹。"""
        distinct = []
        for candidate in self.ranked:
            if not any(
                self.comparator.looks_like(candidate.atoms, other.atoms) for other in distinct
            ):
                distinct.append(candidate)
                if len(distinct) == self.size:
                    break
        self.population = distinct

    def _offspring(self):
        if len(self.population) < 2:
            # 去重后可能只剩一个代表，暂时只做扰动以恢复种群多样性。
            return self.rattle.get_new_individual([self.population[0].atoms])

        i, j = self.rng.choice(len(self.population), size=2, replace=False)
        parents = [self.population[i].atoms, self.population[j].atoms]
        child, desc = self.pairing.get_new_individual(parents)
        if child is None:
            return None, desc
        if self.rng.random() < self.cfg["ga"]["mutation_probability"]:
            # ASE-GA 变异算子会读取父代编号；此时交叉结果尚未送去评价。
            child.info["confid"] = "paired"
            mutant, operation = self.mutations.get_new_individual([child])
            if mutant is not None:
                return mutant, f"{desc} | {operation}"
            desc += " | mutation_failed"  # 退回有效的交叉结果
        return child, desc

    def evolve(self, epoch: int, evaluate: Evaluate) -> None:
        for _ in range(self.cfg["ga"]["offspring_per_epoch"]):
            child, desc = self._offspring()
            x = self.surface.encode(child) if child is not None else None
            candidate = evaluate(x, desc)
            if candidate is not None:
                self.population.append(candidate)
                self._keep_distinct()
