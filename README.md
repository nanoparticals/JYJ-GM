# JYJ-GM · 表面吸附结构全局搜索

[![Tests](https://github.com/nanoparticals/JYJ-GM/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/nanoparticals/JYJ-GM/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-276749.svg)](LICENSE)

用 ASE 在金属表面寻找低能吸附构型。默认示例将两个 Au 原子和两个 Pt 原子放在 Au(111) 表面，用遗传算法（GA）搜索位置，再用 BFGS 弛豫吸附原子和金表层。默认使用 EMT，在 CPU 上即可运行。

## 快速开始

### 1. 安装依赖

推荐使用 Python 3.12。在终端中执行以下命令。若已下载并解压源码，直接进入含有 `main.py` 的目录，从创建虚拟环境开始。

```bash
git clone https://github.com/nanoparticals/JYJ-GM.git
cd JYJ-GM
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Windows PowerShell 请将激活命令替换为 `.\.venv\Scripts\Activate.ps1`。后续命令都在项目根目录执行。

### 2. 运行一次 GA 搜索

```bash
python main.py --algorithm GA --population 6 --epochs 2 --out runs/quick
```

程序先准备 6 个合格起点，再搜索 2 轮。终端会打印最低总能量和结果目录。再次运行时请更换 `--out` 路径，程序会保护已有结果。

### 3. 查看最低能量结构

打开 `runs/quick/summary.csv`，先看 `best_converged` 是否为 `True`，再读取 `best_E`（eV）。也可以在 Python 中直接读取结构。

```python
from ase.io import read

best = read("runs/quick/best.traj")
print("最低总能量", best.get_potential_energy(), "eV")
print("最大力", best.info["fmax"], "eV/Å")
print("吸附原子坐标", best.positions[-4:])  # 默认体系的最后四个原子
```

回到终端，用[复核脚本](examples/verify_emt.py)逐帧检查 EMT 能量和力。

```bash
python examples/verify_emt.py runs/quick
```

| 在 `runs/quick/` 中打开 | 用途 |
| --- | --- |
| `best.traj` | 用 ASE 读取最低能量结构、能量和力 |
| `best.extxyz` | 用支持 XYZ 的软件查看原子位置 |
| `convergence.png` | 查看最低能量随轮数和弛豫次数的变化 |
| `pop_init.traj` | 复用这次搜索的未弛豫起点 |

## 切换和比较算法

用 `python main.py --list-algorithms` 查看算法名，`python main.py --help` 查看全部选项。支持 GA、PSO、HS、BBO、GWO、IGWO、WOA、MVO、ABC 和 ACOR，详见[算法与参数](docs/algorithms.md)。

```bash
# 单独运行粒子群
python main.py --algorithm PSO --population 6 --epochs 3 --out runs/pso

# 复用快速示例的 6 个起点，依次运行 GA 和 PSO
python main.py --initial runs/quick/pop_init.traj --population 6 --algorithms GA PSO --epochs 2 --out runs/pair

# 按对比配置运行全部十种算法
python main.py --config examples/compare.yaml --out runs/compare
```

第二条命令生成 `runs/pair/GA/best.traj` 和 `runs/pair/PSO/best.traj`。打开 `runs/pair/summary.csv` 比较各行的最低总能量 `best_E`、新增弛豫次数 `relaxations` 和迭代总步数 `steps`。

相同轮数的计算量可能不同。[十算法对比配置](examples/compare.yaml)给每种算法设置了 30 次新增弛豫的上限。总能量包含基底和吸附物，计算吸附能还需要参考态。

## 换成自己的体系

将 [config.yaml](config.yaml) 复制为项目根目录的 `my.yaml`，按下表修改已有字段。Git 默认忽略这份本地配置。

| 要改什么 | 配置字段 | 示例 |
| --- | --- | --- |
| 基底和固定层 | `slab.element`、`slab.fix_tag_list` | 双层 Au(111) 用 `Au` 和 `[2]` 固定底层 |
| 吸附原子 | `adsorb.species` | `[Ag, Ag, Au, Au]` 表示 Ag₂Au₂ |
| 搜索方法 | `search.algorithms` | `[GA, PSO]` 让两种算法共享起点 |
| 种群和轮数 | `search.population_size`、`search.epochs` | 先用 `6` 和 `2` 检查配置 |
| 力收敛阈值 | `relax.fmax` | `0.05`，单位 eV/Å |

保存后运行以下命令。命令行参数优先于 YAML。

```bash
python main.py --config my.yaml --out runs/custom
```

更换元素时请确认计算器支持该体系。参见 [Ag₂Au₂ 单层金表面示例](examples/ase_tutorial.yaml)和[本地 MACE 配置](docs/results.md#使用本地-mace-模型)。

直接运行 `python main.py` 会读取 [config.yaml](config.yaml)。默认使用 20 个起点运行 20 轮 GA，结果写入 `out/`。

## 文件与目录

| 路径 | 用途 |
| --- | --- |
| [main.py](main.py) | 解析命令行并启动搜索 |
| [config.yaml](config.yaml) | 设置体系、搜索参数和计算器 |
| [struct_gen.py](struct_gen.py) | 构建表面并生成初始结构 |
| [evaluator.py](evaluator.py) | 计算能量和力，执行局部弛豫 |
| [ga_evolution.py](ga_evolution.py) | 准备共享种群，调度逐轮演化 |
| [src/algorithms/](src/algorithms/) | 实现并注册十种搜索算法 |
| [utils/](utils/) | 校验配置、记录搜索历史、写文件和绘图 |
| [examples/](examples/) | 提供算例配置和 EMT 复核脚本 |
| [docs/](docs/) | 解释算法、代码流程和结果字段 |
| [tests/](tests/) | 测试结构生成、评价和演化 |
| [requirements.txt](requirements.txt) | 列出 CPU 算例的依赖 |
| [pyproject.toml](pyproject.toml) | 配置 pytest 和 Ruff |
| [.github/workflows/tests.yml](.github/workflows/tests.yml) | 自动运行测试和 EMT 复核 |
| [.gitignore](.gitignore) | 排除本地配置、模型和计算结果 |
| [.gitattributes](.gitattributes) | 设置文本换行和二进制文件规则 |
| [LICENSE](LICENSE) | 列出 MIT 许可条款 |

如需在本地运行测试，先执行 `python -m pip install pytest`，再执行 `python -m pytest -q`。

[从 ASE-GA 教程读代码](docs/walkthrough.md) · [算法与参数](docs/algorithms.md) · [结果文件说明](docs/results.md)
