# 十种算法共用一个搜索问题

[注册表](../src/algorithms/__init__.py) 中的每一项都由上游类和一组默认参数组成。[搜索流程](../src/search.py) 依次构造优化器，传入相同的起点和随机种子，调用 `solve()`。算法以坐标向量为输入，以总能量为目标。

## 算法和参数

| 名称 | 方法 | 上游类 | 可调参数及默认值 |
| --- | --- | --- | --- |
| HS | 和声搜索 | `DevHS` | 记忆概率 `c_r=0.95`，音高调整概率 `pa_r=0.05`，带宽 `fw_para=0.05`，衰减系数 `fw_damp=0.999` |
| BBO | 生物地理学优化 | `DevBBO` | 变异概率 `p_m=0.01`，精英数 `n_elites=2` |
| GA | 遗传算法 | `BaseGA` | 交叉概率 `pc=0.95`，变异概率 `pm=0.025` |
| GWO | 灰狼优化 | `OriginalGWO` | 使用 `search` 公共参数 |
| WOA | 鲸鱼优化 | `OriginalWOA` | 使用 `search` 公共参数 |
| IGWO | 改进灰狼优化 | `IGWO` | 系数范围 `a_min=0.02`、`a_max=2.2` |
| PSO | 综合学习粒子群 | `CL_PSO` | 学习系数 `c_local=1.2`，惯性权重 `w_min=0.4`、`w_max=0.9`，刷新阈值 `max_flag=7` |
| MVO | 多元宇宙优化 | `OriginalMVO` | 虫洞概率 `wep_min=0.2`、`wep_max=1.0` |
| ABC | 人工蜂群 | `OriginalABC` | 食物源更新阈值 `n_limits=25` |
| ACOR | 连续域蚁群优化 | `OriginalACOR` | 每轮采样数 `sample_count=25`，选择压力 `intent_factor=0.5`，分布宽度系数 `zeta=1.0` |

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

## 从坐标到能量

1. [表面模块](../src/surface.py) 用 ASE 构造 fcc(111) 基底，按层号固定原子。ASE-GA 的 `StartGenerator` 生成起点，基底原子在前，吸附原子按配置顺序排列。
2. 每个吸附原子占三个归一化坐标。面内覆盖完整晶胞时按周期回绕，局部范围和高度方向采用反射边界。每次解码都从干净基底开始。
3. [评价器](../src/evaluator.py) 检查原子间距，用 BFGS 弛豫自由原子，再检查几何和最大力。优化目标为整个体系的总能量，越低越好。
4. 各算法共享已弛豫的起点，独立缓存评价结果。相同向量再次出现时直接复用已有结果。
5. [结果模块](../src/results.py) 记录每轮最低能量、BFGS 启动次数和迭代步数，并绘制按轮次和计算量对齐的收敛曲线。

## 源码来源

十种方法的选择与 [hasgo-design 的配置](https://github.com/nanoparticals/hasgo-design/blob/efa7014f86212651585a111fb01d42245638b8c9/hasgo_fig2a/config.py) 一致。按照 [Fil-end/HASGO 的构造方式](https://github.com/Fil-end/HASGO/blob/5ba3522dd0f90725a2b005188e21721b6360f0e4/hasgo/main.py#L39-L85)，HS 使用 [HASGO 定制的 DevHS](../src/algorithms/hasgo/)，其余九种直接导入 [MEALPY 3.0.3](https://pypi.org/project/mealpy/3.0.3/)。项目保留上游演化代码，表面结构、弛豫和输出由本项目管理。安装依赖后可离线运行 EMT 算例。
