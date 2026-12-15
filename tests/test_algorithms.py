"""逐个检查策略、退化输入和跨轮状态。这里用小目标函数隔离算法和物理评价。"""

import numpy as np
import pytest
from ase.calculators.singlepoint import SinglePointCalculator

from evaluator import Candidate
from src.algorithms import ALGORITHMS
from src.algorithms.abc import BeeColony
from src.algorithms.bbo import Biogeography
from src.algorithms.ga import GeneticAlgorithm
from src.algorithms.gwo import GreyWolf, ImprovedGreyWolf
from src.algorithms.pso import LearningPSO
from struct_gen import Surface

EXPECTED = ("HS", "BBO", "GA", "GWO", "WOA", "IGWO", "PSO", "MVO", "ABC", "ACOR")


def make_candidate(surface, x, ident, energy):
    atoms = surface.decode(x)
    atoms.info = {"confid": ident}
    atoms.calc = SinglePointCalculator(atoms, energy=energy)
    return Candidate(x.copy(), atoms, energy)


@pytest.fixture
def pool(cfg):
    surface = Surface(cfg)
    initial = []
    for i in range(cfg["search"]["population_size"]):
        x = surface.encode(surface.random_candidate())
        initial.append(make_candidate(surface, x, f"init_{i}", float(i - 4)))
    return surface, initial


@pytest.mark.parametrize("name", EXPECTED)
def test_each_algorithm_proposes_and_replays(name, pool, cfg):
    assert set(ALGORITHMS) == set(EXPECTED) and len(set(ALGORITHMS.values())) == 10
    surface, initial = pool
    before = np.stack([c.x.copy() for c in initial])
    cfg["acor"]["samples"] = 7
    cfg["ga"]["offspring_per_epoch"] = 2

    def one_run():
        calls = []
        optimizer = ALGORITHMS[name](initial, surface, cfg)

        def score(x, op):
            assert x is not None and x.shape == (12,) and np.isfinite(x).all()
            x = surface.bound(x)
            calls.append(x.copy())
            return make_candidate(surface, x, f"trial_{len(calls)}", float(np.sum(x**2)) - 15)

        for epoch in (1, 2):
            optimizer.evolve(epoch, score)
            assert 1 <= len(optimizer.population) <= len(initial)
        assert min(c.energy for c in optimizer.population) < min(c.energy for c in initial)
        return np.array(calls)

    calls = one_run()
    expected_round_size = {"ABC": 10, "GA": 2, "ACOR": 7}.get(name, 5)
    assert len(calls) == 2 * expected_round_size
    assert np.unique(calls, axis=0).shape[0] > 1
    np.testing.assert_array_equal(calls, one_run())
    np.testing.assert_array_equal(before, [c.x for c in initial])


@pytest.mark.parametrize("name", EXPECTED)
def test_rejected_proposals_do_not_empty_population(name, pool, cfg):
    surface, initial = pool
    strategy = ALGORITHMS[name](initial, surface, cfg)
    strategy.evolve(1, lambda x, operation: None)
    assert strategy.population
    assert all(c.atoms.info["confid"].startswith("init_") for c in strategy.population)


def test_pairing_and_mutation_failure_are_separate(pool, cfg, monkeypatch):
    surface, initial = pool
    cfg["ga"]["mutation_probability"] = 1
    ga = GeneticAlgorithm(initial, surface, cfg)
    child = initial[0].atoms.copy()
    child.info = {}
    monkeypatch.setattr(ga.pairing, "get_new_individual", lambda parents: (child, "paired"))

    def failed_mutation(parents):
        assert parents[0].info["confid"]
        return None, "rattle"

    monkeypatch.setattr(ga.mutations, "get_new_individual", failed_mutation)
    offspring, operator = ga._offspring()
    assert offspring is child and "mutation_failed" in operator
    monkeypatch.setattr(ga.pairing, "get_new_individual", lambda parents: (None, "failed"))
    assert ga._offspring() == (None, "failed")


def test_ga_uses_comparator_and_falls_back_to_rattle(pool, cfg):
    surface, initial = pool
    lower = make_candidate(surface, initial[0].x, "lower", initial[0].energy - 0.001)
    ga = GeneticAlgorithm([initial[0], lower], surface, cfg)
    assert len(ga.population) == 1 and ga.population[0] is lower
    trial, desc = ga._offspring()
    assert trial is not None and "rattle" in desc


def test_no_permutation_for_one_element(cfg):
    cfg["adsorb"]["species"] = [79, 79, 79]
    surface = Surface(cfg)
    initial = [
        make_candidate(surface, surface.encode(surface.random_candidate()), str(i), i)
        for i in range(2)
    ]
    ga = GeneticAlgorithm(initial, surface, cfg)
    assert len(ga.mutations.oplist) == 2


def test_bbo_reuses_elite_only_once(pool, cfg):
    surface, initial = pool
    strategy = Biogeography(initial, surface, cfg)
    strategy.evolve(1, lambda x, op: initial[0])
    assert len({c.atoms.info["confid"] for c in strategy.population}) == len(initial)


def test_improved_wolf_has_three_distinct_coefficients(pool, cfg):
    surface, initial = pool
    original = GreyWolf(initial, surface, cfg)
    improved = ImprovedGreyWolf(initial, surface, cfg)
    np.testing.assert_allclose(original.coefficients(0.5), [1, 1, 1])
    alpha, beta, delta = improved.coefficients(0.5)
    assert 0 < alpha < beta < delta
    assert beta == pytest.approx((alpha + delta) / 2)


def test_particle_personal_best_survives_an_uphill_move(pool, cfg):
    surface, initial = pool
    strategy = LearningPSO(initial, surface, cfg)
    worse = make_candidate(surface, initial[1].x, "uphill", 100)
    strategy.evolve(1, lambda x, op: worse)
    assert all(c is worse for c in strategy.population)
    assert all(c is initial[i] for i, c in enumerate(strategy.personal_best))
    assert np.all(strategy.stalled == 1)
    assert np.max(np.abs(strategy.velocity)) <= 0.5


def test_bees_scout_after_stagnation(pool, cfg):
    surface, initial = pool
    cfg["abc"]["limit"] = 1
    strategy = BeeColony(initial, surface, cfg)
    phases = []
    strategy.evolve(1, lambda x, phase: phases.append(phase))
    assert phases == ["employed"] * 5 + ["onlooker"] * 5 + ["scout"] * 5


def test_wolf_center_is_feasible_even_when_mean_has_collisions(pool, cfg):
    surface, initial = pool
    wolf = ImprovedGreyWolf(initial, surface, cfg)
    # 三个结构分别在不同位置，令算术平均恰好把四个原子放在同一点。
    first = initial[0].x
    leaders = np.stack([first, 1 - first, np.full(first.shape, 0.5)])
    assert surface.invalid_reason(surface.decode(leaders.mean(axis=0))) == "too_close"
    center = wolf._center(leaders)
    assert surface.invalid_reason(surface.decode(surface.bound(center))) is None
