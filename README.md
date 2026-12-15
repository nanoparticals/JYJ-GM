# JYJ-GM · 表面吸附与可变晶胞全局搜索

[![Tests](https://github.com/nanoparticals/JYJ-GM/actions/workflows/tests.yml/badge.svg?branch=feature%2Fvariable-cell)](https://github.com/nanoparticals/JYJ-GM/actions/workflows/tests.yml?query=branch%3Afeature%2Fvariable-cell)
[![License: MIT](https://img.shields.io/badge/License-MIT-276749.svg)](LICENSE)

用 ASE 在金属表面搜索低能吸附构型。默认算例把两个 Au 原子和两个 Pt 原子放在 Au(111) 上，固定底层，用和声搜索（HS）提出新位置，再用 EMT 和 BFGS 弛豫。普通 CPU 即可运行。

**[可变晶胞搜索](docs/variable_cell.md)** · [算法框架手册](docs/framework.md) · [加载 NEP 模型](#nep-机器学习势) · [十种算法与参数](docs/algorithms.md) · [单算法配置](examples/configs/) · [十算法对比配置](examples/compare.yaml)

十种算法共用一套接口。HS 使用 [HASGO 的 DevHS](src/algorithms/hasgo/)，其余九种沿用 [HASGO 的加载方式](https://github.com/Fil-end/HASGO/blob/5ba3522dd0f90725a2b005188e21721b6360f0e4/hasgo/main.py#L39-L85)，直接调用 MEALPY。

## 1. 安装

以下命令以 Python 3.12 为例。

```bash
git clone --branch feature/variable-cell https://github.com/nanoparticals/JYJ-GM.git
cd JYJ-GM
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Windows PowerShell 将激活命令换成 `.\.venv\Scripts\Activate.ps1`。下文命令都在项目根目录执行。

## 2. 运行第一次搜索

```bash
python main.py --algorithms HS --epochs 2 --out runs/quick
```

程序会准备 10 个合格起点，再搜索 2 轮。打开 `runs/quick/summary.csv`，查看 `best_eV`（最低总能量）和 `delta_eV`（相对初始最低值的变化）。用 `--out` 为每次实验命名。

在 Python 中读取最低能量结构及其受力。

```python
from ase.io import read

best = read("runs/quick/HS/best.traj")
print("总能量", best.get_potential_energy(), "eV")
print("最大力", best.info["fmax"], "eV/Å")
print("吸附原子坐标", best.positions[-4:])  # 默认体系有四个吸附原子
```

也可以回到终端，独立复算已弛豫结构的 EMT 能量和力。

```bash
python examples/verify_emt.py runs/quick
```

## 3. 切换或比较算法

```bash
# 查看十种算法的简称和实际调用的类
python main.py --list-algorithms

# 用独立配置运行粒子群，结果写入 runs/pso-single/
python main.py --config examples/configs/PSO.yaml

# 复用快速示例的起点，分别运行 GA 和 PSO
python main.py --algorithms GA PSO --initial runs/quick/initial.traj --epochs 2 --out runs/pair

# 比较全部十种算法，每种分配 30 次新增弛豫
python main.py --config examples/compare.yaml
```

可选 `HS`、`BBO`、`GA`、`GWO`、`WOA`、`IGWO`、`PSO`、`MVO`、`ABC`、`ACOR`。用 `--all` 运行全部算法。

[config.yaml](config.yaml) 中的 `search.algorithms` 选择算法，`parameters` 列出十种方法的参数。[examples/configs/](examples/configs/) 按算法简称提供独立 YAML，修改其中的参数即可单独调试。

各算法共享同一批起点。在 `runs/compare/summary.csv` 中，按 `best_eV` 比较能量，按 `relaxations` 和 `steps` 对比新增弛豫次数和 BFGS 总步数。

## 4. 同时搜索晶胞和组成

按 [Chen 和 Cao 的可变晶胞方法](https://doi.org/10.1021/acs.jctc.6c01917)，先选表面超胞和活性原子数，再用同一套十种算法搜索原子坐标。每个组合共享一批起点，跨组合按单位面积的表面巨势 `gamma_eV_A2` 排名，数值越低越稳定。

```bash
# EMT 快速示例，比较 Au(100) 上的 2×2 和旋转的 √5×√5 超胞
python main.py --config examples/variable_cell.yaml --all

# 先预览 Pd(100)–O 的 44 个晶胞、664 组搜索和预算，无需下载模型
python main.py --config examples/variable_cell_pd_o.yaml --plan

# 用 NEP89 实跑 Pd(100)–O 的两个晶胞、六组搜索
python -m pip install -r requirements-nep.txt
python examples/download_nep.py --nep89
python main.py --config examples/variable_cell_pd_o_small.yaml
```

在 `runs/variable-cell/summary.csv` 查看各算法的最优晶胞、组成和累计弛豫次数。打开 `HS/best.traj` 查看和声搜索的优胜结构，`cells.csv` 保留每个组合的结果。矩阵、化学势、覆盖度筛选和起点重放见[可变晶胞手册](docs/variable_cell.md)。

## 5. 换成自己的体系

在根目录新建 `my.yaml`，填入要修改的字段。下面的例子在双层 Au(111) 上搜索 Ag₂Au₂，固定第二层。

```yaml
surface:
  element: Au
  size: [4, 4, 2]
  fixed_layers: [2]
  adsorbates: [Ag, Ag, Au, Au]
search:
  algorithms: [HS, GA]
  population: 10
  epochs: 3
parameters:
  GA: {pm: 0.05}
relax:
  fmax: 0.05
```

```bash
python main.py --config my.yaml --out runs/custom
```

默认值见 [config.yaml](config.yaml)，命令行优先于算例文件。直接运行 `python main.py` 会搜索 3 轮 HS，结果写入 `runs/search/`。另有[单层金表面算例](examples/ase_tutorial.yaml)，采用 [ASE-GA 教程](https://dtu-energy.github.io/ase-ga/tutorials/ga_optimize.html)的体系和初始结构生成方法。

## 6. 选择能量计算器

十种算法共用一个 ASE 计算器。默认的 `name: emt` 使用 ASE 自带的 EMT 势。切换势能模型后，BFGS 使用新模型给出的力弛豫结构，搜索算法按弛豫后的总能量排序。

### NEP 机器学习势

在 [examples/nep.yaml](examples/nep.yaml) 中用 `name` 选择 NEP，用 `model_path` 指定模型文件。

```yaml
calculator:
  name: "nep"
  model_path: "models/nep.txt"
```

已有 NEP4 势文件时，将 `model_path` 换成你的路径。支持绝对路径、`~/` 和相对于运行目录的路径。模型应覆盖基底和吸附物的全部元素。要将 NEP 设为默认计算器，在 [config.yaml](config.yaml) 中修改这两项，安装依赖后直接执行 `python main.py`。

```bash
# 安装基础依赖和 Calorine 的 ASE 计算器
python -m pip install -r requirements-nep.txt

# 使用自己的模型时跳过这一步。示例权重覆盖 Au 和 Pt
python examples/download_nep.py

# 默认运行 HS，最低能量结构写入 runs/nep/HS/best.traj
python main.py --config examples/nep.yaml

# 使用相同的 NEP 模型比较十种算法
python main.py --config examples/nep.yaml --all --epochs 20 --max-relaxations 30 --out runs/nep-all
```

示例使用 [GPUMD 的 UNEP-v1](https://github.com/brucefan1983/GPUMD/blob/v5.9.1/potentials/nep/Song-2024-UNEP-v1-AgAlAuCrCuMgMoNiPbPdPtTaTiVWZr.txt) 和 [Calorine 的 CPUNEP](https://calorine.materialsmodeling.org/get_started/ase_calculators.html)。下载脚本核对 SHA-256 后将权重保存到 `models/nep.txt`，保留已有文件。复算方法见[手册中的 NEP 示例](docs/framework.md#用-nep-复算能量和力)。

### MACE 机器学习势

安装 PyTorch 和 `mace-torch`，在 `my.yaml` 中填写本地模型路径和计算设备。

```yaml
calculator:
  name: mace
  model_path: /path/to/model.model
  device: cpu
  dtype: float64
```

## 7. 读取输出

下表以固定晶胞的 `runs/quick/` 为起点。可变晶胞的每个 `cells/<晶胞>/<组成>/` 也采用这套目录结构。其他算法把 `HS/` 换成相应简称。

| 路径 | 内容 |
| --- | --- |
| `summary.csv`、`convergence.png` | 逐算法汇总，按轮数和弛豫次数绘制的收敛曲线 |
| `run.json` | 生效的参数、上游类名、软件版本和 NEP 权重的 SHA-256 |
| `initial.traj`、`initial_relaxed.traj` | 逐帧对应的弛豫前后起点 |
| `initial.csv` | 起点的能量、最大力和筛选状态 |
| `HS/best.traj`、`HS/best.extxyz` | 最低能量结构，前者保留 ASE 约束和力 |
| `HS/history.csv` | 每轮最优值和累计成本，第 0 轮为共享起点 |
| `HS/evaluations.csv` | 新提案的评价结果与状态 |
| `HS/candidates.traj` | 按评价顺序保存的新增合格结构 |

## 项目文件

| 路径 | 用途 |
| --- | --- |
| [main.py](main.py) · [config.yaml](config.yaml) | 命令行入口与默认算例 |
| [src/algorithms/](src/algorithms/) | 注册十种算法，统一构造优化器 |
| [src/config.py](src/config.py) | 合并与校验参数 |
| [src/lattice.py](src/lattice.py) | 枚举整数矩阵，构造表面超胞 |
| [src/surface.py](src/surface.py) · [src/sites.py](src/sites.py) | 准备起点、转换坐标、检查周期距离 |
| [src/variable_cell.py](src/variable_cell.py) | 按面积倍率安排晶胞、组成和预算 |
| [src/composition.py](src/composition.py) | 计算化学势，按覆盖度筛选组成 |
| [src/cell_results.py](src/cell_results.py) | 汇总表面巨势与最优结构 |
| [src/calculators.py](src/calculators.py) | 加载 EMT、NEP 和 MACE 计算器 |
| [src/evaluator.py](src/evaluator.py) | 弛豫结构并检查收敛 |
| [src/search.py](src/search.py) | 共享起点、调用优化器、控制预算 |
| [src/results.py](src/results.py) | 记录能量、轨迹和收敛曲线 |
| [examples/](examples/) · [docs/](docs/) | 可运行算例、复核脚本与算法说明 |
| [tests/](tests/) · [.github/workflows/](.github/workflows/) | 本地测试与持续集成 |
| [requirements.txt](requirements.txt) · [requirements-nep.txt](requirements-nep.txt) | 基础安装与 NEP 安装 |
| [pyproject.toml](pyproject.toml) | 测试与代码格式配置 |

本地测试可运行 `python -m pip install pytest` 和 `python -m pytest -q`。项目采用 [MIT 许可](LICENSE)，上游文件的署名和许可见 [HASGO 源码说明](src/algorithms/hasgo/README.md)。
