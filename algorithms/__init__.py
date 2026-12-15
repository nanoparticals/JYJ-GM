"""全局搜索算法注册表。YAML、命令行和运行器只从这一处读取名称。"""

from .abc import BeeColony
from .acor import ContinuousAntColony
from .bbo import Biogeography
from .ga import GeneticAlgorithm
from .gwo import GreyWolf, ImprovedGreyWolf
from .hs import HarmonySearch
from .mvo import MultiVerse
from .pso import LearningPSO
from .woa import Whale

ALGORITHMS = {
    "HS": HarmonySearch,
    "BBO": Biogeography,
    "GA": GeneticAlgorithm,
    "GWO": GreyWolf,
    "WOA": Whale,
    "IGWO": ImprovedGreyWolf,
    "PSO": LearningPSO,
    "MVO": MultiVerse,
    "ABC": BeeColony,
    "ACOR": ContinuousAntColony,
}
