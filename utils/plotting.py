"""无图形界面也可生成对比图。左图按轮，右图按每一次实际弛豫采样。"""

from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator

COLORS = (
    "#007878",
    "#d66013",
    "#2856b6",
    "#ad3973",
    "#6c49a6",
    "#985931",
    "#2b8750",
    "#45546a",
    "#b98b03",
    "#0087b3",
)


def plot_curves(path, curves, costs):
    fig = Figure(figsize=(14, 5), facecolor="white")
    left, right, summary = fig.subplots(1, 3, width_ratios=[1, 1, 1.04])
    fig.subplots_adjust(left=0.07, right=0.98, top=0.79, bottom=0.16, wspace=0.25)
    fig.text(0.07, 0.91, "Surface structure search", fontsize=18, weight="bold", color="#142c42")
    baseline = curves[0][0]["best_E"]
    fig.text(
        0.07,
        0.845,
        f"Shared initial minimum   {baseline:.6f} eV     /     Lower is better",
        fontsize=10,
        color="#45546a",
    )
    for ax, data, key, label in [
        (left, curves, "gen", "Epoch"),
        (right, costs, "relaxations", "New BFGS runs"),
    ]:
        for i, rows in enumerate(data):
            x = [row[key] for row in rows]
            y = [row["delta_E"] for row in rows]
            color = COLORS[i % len(COLORS)]
            ax.step(
                x, y, where="post", color=color, lw=1.8, linestyle=("-", "--", "-.", ":")[i % 4]
            )
            ax.plot(x[-1], y[-1], "o", color=color, markersize=4)
        ax.set_xlabel(label, labelpad=9)
        ax.set_xlim(left=0, right=max(1, max(row[-1][key] for row in data)) * 1.03)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=6, integer=True))
        ax.grid(axis="y", color="#dfe6eb", lw=0.7)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#a8b4c0")
        ax.tick_params(length=0, pad=7, colors="#45546a")
    left.set_ylabel("Change in best energy (eV)", labelpad=9)
    # 曲线重叠时右侧仍能查到各算法的数值，避免仅凭颜色、线型判断排名。
    summary.set_axis_off()
    summary.set(xlim=(0, 1), ylim=(0, 1))
    for x, title, align in [
        (0, "Method", "left"),
        (0.56, "ΔE (eV)", "right"),
        (0.75, "Runs", "right"),
        (1, "Steps", "right"),
    ]:
        summary.text(x, 0.95, title, ha=align, weight="bold", color="#142c42", fontsize=10)
    for i, curve in enumerate(curves):
        row = curve[-1]
        y = 0.87 - 0.091 * i
        summary.plot(
            [0, 0.1],
            [y, y],
            color=COLORS[i % len(COLORS)],
            lw=2,
            linestyle=("-", "--", "-.", ":")[i % 4],
        )
        summary.text(0.14, y, row["algorithm"], color="#142c42", va="center")
        summary.text(0.56, y, f"{row['delta_E']:.5f}", ha="right", va="center", family="monospace")
        summary.text(0.75, y, str(row["relaxations"]), ha="right", va="center", family="monospace")
        summary.text(1, y, str(row["steps"]), ha="right", va="center", family="monospace")
    fig.savefig(path, dpi=160)
