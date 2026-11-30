# 绘图接口

绘图函数接收已读入的数据对象和用户创建的 Matplotlib Axes，内部调用
scidata.processing 提取数据，再绘制到传入的 ax 上。

```python
from scidata.plotting import (
    plot_eos_curve,
    plot_opacity_curve,
    plot_opacity_spectrum,
    plot_pcolormesh,
)
```

| 函数 | 提取接口 | Matplotlib 方法 | 返回对象 |
| --- | --- | --- | --- |
| `plot_eos_curve` | get_eos_curve | ax.plot | Line2D 列表 |
| `plot_opacity_curve` | get_opacity_curve | ax.plot | Line2D 列表 |
| `plot_opacity_spectrum` | get_opacity_spectrum | ax.stairs | StepPatch |
| `plot_pcolormesh` | get_hydro_mesh | ax.pcolormesh | QuadMesh |

## EOS 曲线

```python
lines = plot_eos_curve(
    ax, eos, "electron_pressure", mass_density=0.01,
    color="blue", linestyle="--", label="Electron pressure",
)
```

temperature/mass_density 必须且只能固定一个；samples 可指定变化轴采样点。
原样支持 ax.plot 的位置样式参数，例如在 field 后传入 `"o-"`。
各元素电荷态等二维曲线数组按列绘制，多于二维的数组交由 Matplotlib 报错。

## 不透明度曲线

```python
lines = plot_opacity_curve(
    ax, opacity, "rosseland_opacity", energy_group=0,
    mass_density=0.01, color="orange", label="Group 0",
)

lines = plot_opacity_curve(
    ax, opacity, "gray_planck_opacity", temperature=100,
)
```

多群字段须提供零基 energy_group，灰字段不接受该参数。固定参数及 samples
的规则同 processing 层。

## 多群光谱

```python
patch = plot_opacity_spectrum(
    ax, opacity, "planck_absorption_opacity", temperature=500, mass_density=0.01,
    coordinate_scale="log", baseline=None, label="Planck absorption",
)
```

使用原始能群边界绘制阶梯，不把群值连接为能群中心折线。baseline、fill、
color 等参数原样传给 ax.stairs；未指定时采用 Matplotlib 自身的默认值。
能群边界原样传递，不替换无穷大上边界，显示范围和源边界由调用者确定。

## 二维流体场

```python
from matplotlib.colors import LogNorm

image = plot_pcolormesh(
    ax, hydro, "electron_temperature", axes=("x", "y"),
    cmap="inferno", norm=LogNorm(), rasterized=True,
)
fig.colorbar(image, ax=ax, label="Electron temperature (eV)")
```

axes 传给 get_hydro_mesh，用于确定或交换横纵方向；其他绘图参数原样传给
ax.pcolormesh。网格整理、空缺与非有限值遮罩均复用 processing 层。

## 通用约定

- 不创建 Figure、不管理子图，不设置坐标范围、标题、标签、图例、colorbar、
  纵横比或显示坐标尺度，不调用 show/savefig。Matplotlib 自身的自动行为保留。
- 数据提取的参数先交给 processing，其余位置和关键字参数传给相应绘图方法。
- coordinate_scale="log" 仅改变温度/密度插值权重，不改变物理量数值或显示
  坐标尺度。显示对数坐标需由用户调用 ax.set_xscale/ax.set_yscale。
- 这些函数不修改输入数据，不直接查询 raw_fields，不额外计算物理量。
- 已有 processing 结果时，可以直接使用原生 Matplotlib 方法绘制，避免重复提取。

Matplotlib 作为可选依赖，通过项目的 plot 安装选项声明；绘图模块自身不导入
pyplot，也不会在导入时选择后端或创建图形。
