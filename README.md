# JYJ-GM · 表面吸附结构全局搜索

[![Tests](https://github.com/nanoparticals/JYJ-GM/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/nanoparticals/JYJ-GM/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-276749.svg)](LICENSE)

在金属表面寻找低能吸附构型。默认体系为 **Au₂Pt₂ / Au(111)**。全局搜索改变四个吸附原子的位置，BFGS 弛豫吸附原子和金表层，金底层固定。默认使用 CPU 上的 EMT 计算器，也可接入本地 MACE 模型。

## 快速开始

推荐使用 Python 3.12。下面的命令克隆项目、安装依赖，然后用遗传算法搜索两轮。

```bash
git clone https://github.com/nanoparticals/JYJ-GM.git
cd JYJ-GM
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python main.py --population 6 --epochs 2 --out runs/quick
```

Windows PowerShell 使用 `.venv\Scripts\Activate.ps1` 激活环境。运行后，打开 `runs/quick/best.traj` 查看最低能量构型，`energy.log` 查看逐轮能量，`convergence.png` 查看收敛曲线。重新运行时请用 `--out` 选择新目录。

不带参数运行 `python main.py` 会读取 [config.yaml](config.yaml)，默认使用 20 个起点运行 20 轮 GA，每轮尝试一个子代，结果写入 `out/`。

## 项目结构

| 文件 | 职责 |
| --- | --- |
| [config.yaml](config.yaml) | 设置表面、吸附元素、放置盒、算法、计算器与收敛条件 |
| [main.py](main.py) | 读取配置，处理命令行选项，启动搜索 |
| [struct_gen.py](struct_gen.py) | 构建基底，生成或读取起点，检查周期边界与原子间距 |
| [evaluator.py](evaluator.py) | 加载 EMT 或 MACE，执行 BFGS，保存能量和力 |
| [ga_evolution.py](ga_evolution.py) | 弛豫共享起点，调用各算法逐轮演化，汇总结果 |

想修改搜索方法，先看 [algorithms/](algorithms/) 中对应的文件。配置校验、历史记录、输出和绘图集中在 [utils/](utils/)。原有的 `generate_initial_population(cfg)` 和 `run_ga_evolution(cfg)` 仍可分两步调用，见 [ASE-GA 教程与代码导读](docs/walkthrough.md)。

## 选择算法

| 命令名 | 方法 | 命令名 | 方法 |
| --- | --- | --- | --- |
| [GA](algorithms/ga.py) | ASE-GA 结构遗传算法 | [PSO](algorithms/pso.py) | 综合学习粒子群 |
| [HS](algorithms/hs.py) | 和声搜索 | [BBO](algorithms/bbo.py) | 生物地理学优化 |
| [GWO](algorithms/gwo.py) | 灰狼优化 | [IGWO](algorithms/gwo.py) | 改进灰狼优化 |
| [WOA](algorithms/woa.py) | 鲸鱼优化 | [MVO](algorithms/mvo.py) | 多宇宙优化 |
| [ABC](algorithms/abc.py) | 人工蜂群 | [ACOR](algorithms/acor.py) | 连续蚁群优化 |

```bash
# 单独运行粒子群
python main.py --algorithm PSO --epochs 5 --out runs/pso

# 让三个算法共用相同的起点
python main.py --algorithms GA HS ABC --population 6 --epochs 2 --out runs/three

# 运行十种算法的对比配置
python main.py --config examples/compare.yaml --out runs/compare
```

[对比配置](examples/compare.yaml)让十种算法共用 8 个起点，每种方法最多新增 30 次 BFGS 或运行 20 轮，先达到的条件生效。查看 `summary.csv` 中的 `best_E`、`relaxations` 和 `steps`，可以同时比较最低总能量、弛豫次数和实际迭代步数。吸附能还需要一致的参考态。

命令行参数优先于 YAML。用 `python main.py --help` 查看全部选项。切换体系可参考 [Ag₂Au₂ 单层金表面示例](examples/ase_tutorial.yaml)。

[算法原理和参数](docs/algorithms.md) · [结果读取、复用起点和 MACE 配置](docs/results.md)

## 本地验证

计算结果保存在本机。运行快速示例后，可用独立的 EMT 计算器逐帧复算能量与受力。测试套件使用临时目录，自行生成测试所需的结构。

```bash
python examples/verify_emt.py runs/quick
python -m pip install pytest
python -m pytest -q
```

## 参考与许可

结构生成、交叉和变异参考 [ASE-GA 官方教程](https://dtu-energy.github.io/ase-ga/tutorials/ga_optimize.html)。算法选择参考 [hasgo-design](https://github.com/nanoparticals/hasgo-design/blob/efa7014f86212651585a111fb01d42245638b8c9/hasgo_fig2a/config.py)。GA 使用 ASE-GA 结构算子，其余九种在本项目中用 NumPy 实现。具体变体、边界处理及如何增加新算法见[算法说明](docs/algorithms.md)。

本项目采用 [MIT 许可证](LICENSE)。第三方依赖及外部模型适用各自的许可。仓库不包含 MACE 权重。
