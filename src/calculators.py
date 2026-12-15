"""根据配置创建 ASE 计算器。只有选中机器学习势时才导入对应依赖。"""

from pathlib import Path

from ase.calculators.emt import EMT, parameters

from .surface import Surface


def _model_path(cfg: dict) -> Path:
    value = cfg.get("model_path")
    name = cfg["name"].upper()
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"请在 calculator.model_path 指定本地 {name} 模型文件")
    path = Path(value).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"calculator.model_path 找不到 {name} 模型文件 {path}")
    return path


def _nep(path: Path):
    try:
        from calorine.calculators import CPUNEP
        from calorine.nep import read_model
    except ImportError as exc:
        raise ImportError("使用 NEP 请运行 python -m pip install -r requirements-nep.txt") from exc

    try:
        # CPUNEP 在首次求力时才读入底层网络，先核对参数数量，避免截断文件进入搜索。
        read_model(str(path))
        calc = CPUNEP(str(path))
    except (OSError, ValueError, KeyError, IndexError, RuntimeError) as exc:
        raise ValueError(f"无法加载 NEP 模型 {path}，请检查 NEP4 势文件。{exc}") from exc
    # 偶极矩或极化率模型也能被 CPUNEP 读取，弛豫需要能量和力两项。
    if not {"energy", "forces"}.issubset(calc.implemented_properties):
        raise ValueError(
            f"请在 calculator.model_path 指定能预测能量和力的 NEP 势文件，当前为 {path}"
        )
    return calc


def _mace(path: Path, cfg: dict):
    if cfg["dtype"] not in ("float32", "float64"):
        raise ValueError("calculator.dtype 应为 float32 或 float64")
    if not isinstance(cfg["device"], str) or not cfg["device"].strip():
        raise ValueError("请指定 calculator.device，例如 cpu 或 cuda")
    try:
        from mace.calculators import MACECalculator
    except ImportError as exc:
        raise ImportError("使用 MACE 需要额外安装 PyTorch 和 mace-torch") from exc
    return MACECalculator(model_paths=str(path), device=cfg["device"], default_dtype=cfg["dtype"])


def get_calculator(cfg: dict, surface: Surface):
    """在创建结果目录前核对模型和元素。十种搜索算法共用一个 ASE 计算器。"""
    name = cfg["name"]
    if name == "mace":
        return _mace(_model_path(cfg), cfg)
    if name == "emt":
        calc, supported = EMT(), parameters.keys()
    elif name == "nep":
        calc = _nep(_model_path(cfg))
        supported = calc.supported_species
    else:
        raise ValueError("calculator.name 应为 emt、nep 或 mace")

    symbols = (surface.slab + surface.adsorbates).get_chemical_symbols()
    missing = sorted(set(symbols).difference(supported))
    if missing:
        raise ValueError(f"{name.upper()} 缺少元素 {', '.join(missing)}，请更换模型或计算器")
    return calc
