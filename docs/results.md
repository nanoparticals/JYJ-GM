# 结果文件与计算器配置

单算法的文件直接写到结果目录。多算法运行时，各自的结果在 `GA/`、`PSO/` 等子目录，共享文件放在上一级。

| 位置 | 文件 | 内容 |
| --- | --- | --- |
| 共享 | `run.json` | 生效配置、种子、依赖版本、起点来源 |
| 共享 | `pop_init.traj`、`initial_relaxed.traj` | 入选起点弛豫前、后的结构，按编号对应 |
| 共享 | `initial_evaluations.csv` | 每次初始尝试的结果和合格者编号，包括未收敛的尝试 |
| 共享 | `curves.csv`、`relaxations.csv`、`summary.csv` | 逐轮、逐次弛豫、各算法最终统计 |
| 共享 | `convergence.png` | 对比图，`io.plot: false` 可关闭 |
| 各算法 | `best.traj`、`best.extxyz` | 最低能量结构，优先用 ASE 轨迹保留全部精度 |
| 各算法 | `all_candidates.traj` | 初始种群和全部新合格结构，按能量升序排列，缓存命中不重复写入 |
| 各算法 | `energy.log` | 原版三列格式，末列为本轮新接受结构的最低能量，没有时为 NaN |
| 各算法 | `evaluations.csv` | 逐个提案的算子、状态、能量、最大力、步数、收敛标记和来源 |
| 各算法 | `opt_XXX.traj`、`gen_XXX.traj` | 轮末种群和本轮新合格结构。无新结构时不写 gen，长计算可设 `io.save_generations: false` |

运行 [README 中的快速示例](../README.md#快速开始)后，用 ASE 读取已保存的能量和力。若执行了多算法对比，可把路径替换为 `runs/compare/GA/best.traj`。

```python
from ase.io import read

best = read("runs/quick/best.traj")
print(best.get_potential_energy(), best.info["fmax"], best.info["converged"])
print(best.constraints, best.info["operator"])
```

## 如何读汇总表

`summary.csv` 中每个算法一行，表示它结束时的状态。

| 字段 | 含义 |
| --- | --- |
| `gen` | 最后一次执行的轮号。第 0 轮是初始种群 |
| `best_E`、`delta_E` | 历史最低总能量及其相对初始最低值的变化，单位 eV |
| `best_fmax`、`best_converged` | 最优结构中自由原子的最大力（eV/Å）及是否收敛 |
| `e_offspring` | 最后一轮新合格结构的最低能量，缺失时为空 |
| `proposals`、`accepted`、`rejected`、`cached` | 累计提案数，以及其中新合格、被拒和复用缓存的数量 |
| `relaxations`、`steps` | 新启动的 BFGS 次数和实际迭代总步数，不含共享起点 |
| `converged` | 新启动的 BFGS 中达到力收敛条件的次数 |

## 复用同一批起点

在仓库根目录运行以下命令。第一条只准备 20 个起点，第二条让 GA 和 ACOR 共用它们。

```bash
python main.py --epochs 0 --out runs/start
python main.py --initial runs/start/pop_init.traj --algorithms GA ACOR --epochs 2 --out runs/replay
```

`--initial` 读取未弛豫的结构，要求种群大小、元素顺序、晶胞、基底和放置盒匹配。程序会用当前计算器重新弛豫，保留输入文件。该选项只复用结构，不恢复算法的轮数、速度或随机数状态。

## 迁移旧版 GA 配置

兼容旧版五文件项目的 YAML。旧的 `ga.population_size`、`ga.n_to_test`、`ga.ratio_covalent` 分别映射到 `search.population_size`、`search.epochs`、`search.ratio_covalent`。吸附原子数从 `adsorb.species` 推导，旧的 `ga.n_top` 如保留必须与之相等。

新配置默认要求 BFGS 达到 `0.05 eV/Å`，最多 500 步。含旧字段 `ga.n_to_test` 且未显式指定 `relax.require_converged` 时，为兼容原脚本，允许达到步数上限的有限结果参与排序并打印提示。正式搜索建议显式设置 `require_converged: true`，复核 `best_fmax` 和 `best_converged`。

## 使用本地 MACE 模型

MACE 按需加载。先在独立环境安装与设备匹配的 PyTorch、项目依赖和 `mace-torch`，再替换配置中的计算器段。模型须是受信任且覆盖当前元素和结构类型的本地文件。程序不会附带或自动下载权重。

```yaml
calculator:
  name: mace
  model_path: /absolute/path/to/model.model
  device: cpu
  default_dtype: float64
```
