"""表面结构全局搜索的命令行入口。直接运行 python main.py 使用 config.yaml。"""

import argparse
from pathlib import Path

import yaml

from ga_evolution import run_search
from src.algorithms import ALGORITHMS
from utils.settings import load_config


def main(argv=None):
    """读取配置，执行搜索，打印各算法的最低能量。"""
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.list_algorithms:
        for name, algorithm in ALGORITHMS.items():
            print(f"{name:5} {algorithm.__name__}")
        return

    try:
        cfg = config_from_args(args)
        summary = run_search(cfg, args.initial)
    except (OSError, ValueError, RuntimeError, ImportError, yaml.YAMLError) as exc:
        parser.error(str(exc))

    for row in summary:
        print(
            f"{row['algorithm']:5} 最低总能量 {row['best_E']:.6f} eV，"
            f"相对初始最低值 {row['delta_E']:+.6f} eV"
        )
    print(f"结果目录 {Path(cfg['io']['outdir']).resolve()}")


def config_from_args(args) -> dict:
    """只覆盖命令行显式给出的参数，其他设置沿用 YAML。"""
    search = {}
    if args.all or args.algorithms:
        search["algorithms"] = list(ALGORITHMS) if args.all else args.algorithms
    for key, value in (
        ("epochs", args.epochs),
        ("population_size", args.population),
        ("seed", args.seed),
        ("max_relaxations", args.max_relaxations),
    ):
        if value is not None:
            search[key] = value
    cfg = load_config(args.config, search_overrides=search)
    if args.out is not None:
        cfg["io"].update(outdir=str(args.out), pop_init_traj=str(args.out / "pop_init.traj"))
    return cfg


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="在同一批 ASE 初始结构上运行全局优化。命令行参数优先于 YAML。",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "运行示例\n"
            "  python main.py --algorithm GA --population 6 --epochs 2 --out runs/quick\n"
            "  python main.py --algorithms GA PSO --epochs 2 --out runs/pair\n"
            "  python main.py --config examples/compare.yaml --out runs/compare"
        ),
    )
    parser.add_argument("--config", default="config.yaml", help="YAML 参数文件，默认 config.yaml")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument(
        "--algorithms",
        "--algorithm",
        nargs="+",
        type=str.upper,
        choices=ALGORITHMS,
        metavar="NAME",
        help="一个或多个算法名，用空格分隔。可用名称见 --list-algorithms",
    )
    selection.add_argument("--all", action="store_true", help="依次执行全部十种算法")
    parser.add_argument("--list-algorithms", action="store_true", help="列出算法并退出")
    parser.add_argument("--epochs", type=int, help="每种算法的轮数，0 表示只准备起点")
    parser.add_argument("--max-relaxations", type=int, help="每种算法新增 BFGS 次数上限")
    parser.add_argument("--population", type=int, help="初始种群大小")
    parser.add_argument("--seed", type=int, help="初始生成与搜索的随机种子")
    parser.add_argument("--initial", type=Path, help="复用未弛豫的起点，帧数须等于种群大小")
    parser.add_argument("--out", type=Path, help="新结果目录，同时将初始轨迹放在该目录内")
    return parser


if __name__ == "__main__":
    main()
