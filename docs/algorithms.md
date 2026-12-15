# 十种算法配置与参数

[注册表](../src/algorithms/__init__.py) 中的每一项都由上游类和一组默认参数组成。[搜索流程](../src/search.py) 依次构造优化器，传入相同的起点和随机种子，调用 `solve()`。算法以坐标向量为输入，以总能量为目标。

[可变晶胞搜索](variable_cell.md)沿用下表的算法名和参数。`python main.py --config examples/variable_cell.yaml --all` 会在每个晶胞和组成上分别运行十种算法。

## 选择配置

点击算法简称可直接打开对应的 YAML。单算法文件继承 [config.yaml](../config.yaml) 的表面、势能模型和弛豫设置，并给出算法名称、专用参数、搜索预算和结果目录。GWO 与 WOA 的 `{}` 表示使用公共搜索参数。

```bash
# 单独运行 GA
python main.py --config examples/configs/GA.yaml

# 使用同一批起点依次运行全部十种算法
python main.py --config examples/compare.yaml
```

[算法框架手册](framework.md) 讲解坐标生成、能量评价和接入新优化器的过程。[十算法对比配置](../examples/compare.yaml) 从根目录的 `config.yaml` 读取十种方法的专用参数。

| 配置 | 方法 | 上游类 | 可调参数及默认值 |
| --- | --- | --- | --- |
| [HS](../examples/configs/HS.yaml) | 和声搜索 | `DevHS` | 记忆概率 `c_r=0.95`，音高调整概率 `pa_r=0.05`，带宽 `fw_para=0.05`，衰减系数 `fw_damp=0.999` |
| [BBO](../examples/configs/BBO.yaml) | 生物地理学优化 | `DevBBO` | 变异概率 `p_m=0.01`，精英数 `n_elites=2` |
| [GA](../examples/configs/GA.yaml) | 遗传算法 | `BaseGA` | 交叉概率 `pc=0.95`，变异概率 `pm=0.025` |
| [GWO](../examples/configs/GWO.yaml) | 灰狼优化 | `OriginalGWO` | 使用 `search` 公共参数 |
| [WOA](../examples/configs/WOA.yaml) | 鲸鱼优化 | `OriginalWOA` | 使用 `search` 公共参数 |
| [IGWO](../examples/configs/IGWO.yaml) | 改进灰狼优化 | `IGWO` | 系数范围 `a_min=0.02`、`a_max=2.2` |
| [PSO](../examples/configs/PSO.yaml) | 综合学习粒子群 | `CL_PSO` | 学习系数 `c_local=1.2`，惯性权重 `w_min=0.4`、`w_max=0.9`，刷新阈值 `max_flag=7` |
| [MVO](../examples/configs/MVO.yaml) | 多元宇宙优化 | `OriginalMVO` | 虫洞概率 `wep_min=0.2`、`wep_max=1.0` |
| [ABC](../examples/configs/ABC.yaml) | 人工蜂群 | `OriginalABC` | 食物源更新阈值 `n_limits=25` |
| [ACOR](../examples/configs/ACOR.yaml) | 连续域蚁群优化 | `OriginalACOR` | 每轮采样数 `sample_count=25`，选择压力 `intent_factor=0.5`，分布宽度系数 `zeta=1.0` |

## 自定义多算法对比

在 `my.yaml` 中配置 GA 和 ACOR，将 GA 变异概率设为 0.05，ACOR 每轮采样 10 次。

```yaml
search:
  algorithms: [GA, ACOR]
  population: 10
  epochs: 5
  max_relaxations: 20
parameters:
  GA: {pm: 0.05}
  ACOR: {sample_count: 10}
```

在项目根目录运行 `python main.py --config my.yaml --out runs/ga-acor`。打开 `runs/ga-acor/summary.csv` 比较两种算法。

## 源码来源

十种方法的选择与 [hasgo-design 的配置](https://github.com/nanoparticals/hasgo-design/blob/efa7014f86212651585a111fb01d42245638b8c9/hasgo_fig2a/config.py) 一致。按照 [Fil-end/HASGO 的构造方式](https://github.com/Fil-end/HASGO/blob/5ba3522dd0f90725a2b005188e21721b6360f0e4/hasgo/main.py#L39-L85)，HS 使用 [HASGO 定制的 DevHS](../src/algorithms/hasgo/)，其余九种直接导入 [MEALPY 3.0.3](https://pypi.org/project/mealpy/3.0.3/)。项目保留上游演化代码，表面结构、弛豫和输出由本项目管理。安装依赖后可离线运行 EMT 算例。
