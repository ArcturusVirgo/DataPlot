# 科学数据提取

当前公开接口：

```python
from scidata.processing import (
    get_eos_point, get_eos_curve,
    get_opacity_spectrum, get_opacity_curve,
    get_hydro_point, get_hydro_line, get_hydro_mesh,
)
```

这些函数使用已读入的数据对象，不读取文件、不绘图、不修改输入，不依赖
SciPy 或 Matplotlib。只查询标准/自定义字段，不直接查询 raw_fields 或坐标轴。

## 内部分工

- `_interpolation.py`：通用 NumPy 多线性插值，仅接收数组、维度名称、
  坐标映射和查询映射，不识别温度、密度等物理含义，也不依赖 Dataset/Field。
- `_query.py`：从数据对象提取字段，组织点查询、曲线和结果元信息；查询哪些
  坐标、固定哪些参数、沿哪个轴采样，全部由调用者传入。
- `eos.py`、`opacity.py`：保留温度和质量密度的领域约定，以及能群选择等逻辑。
- `hydro.py`：空间单元的点查询、线采样及二维公共网格整理，不使用参数表插值内核。

底层内部接口为：

```python
values_out, remaining_dims, actual_coordinates = _interpolate(
    values, dims, axes, query,
    coordinate_scale="linear", bounds="raise",
)
```

`dims` 按 values 的维度顺序给出名称；`axes` 为 `{坐标名: 一维坐标数组}`，
至少包含 query 中的所有坐标；`query` 为非空的 `{坐标名: 查询位置}`。
查询值可以是标量或可广播的数组。只对显式查询的维度进行插值，未查询的
维度按原顺序保留。返回数值的形状为查询数组广播形状加上保留维度的形状。

该内核支持一维、二维及更多维度的直角参数网格，各轴间距可不均匀。
查询轴不在字段维度中时，该方向视为常量，仍按提供的坐标轴检查边界；
对外领域接口要求字段至少包含一个查询维度。元素和能群默认不作为连续
插值轴；AMR 空间采样不直接套用这一算法。

本次调整不改变以下公开函数签名、返回字段和绘图调用方式，不增加 SciPy 依赖。

## 返回格式

各函数均返回字典，共用以下基本字段；流体网格还提供下文列出的边界字段：

| 键 | 含义 |
| --- | --- |
| `field` | 被提取的字段名 |
| `values` | NumPy 数组，状态点的标量结果为零维数组 |
| `dims` | values 的维度及排列顺序 |
| `unit` | 物理量单位，沿用输入字段 |
| `description` | 原字段说明 |
| `coordinates` | 实际查询坐标，以及保留维度的坐标数组 |
| `coordinate_units` | 各坐标的单位 |
| `metadata` | 插值选项、请求坐标、原字段元信息和源路径 |

EOS、不透明度结果的 `metadata["requested_coordinates"]` 保存调用者请求的坐标；
`coordinates` 保存实际使用的坐标。数值数组和返回的坐标数组均为独立副本。
曲线结果还有 `metadata["varying_axis"]` 指明变化轴。

## EOS 状态点

```python
result = get_eos_point(
    eos, "electron_pressure", temperature=100, mass_density=0.01,
)
pressure = result["values"].item()
unit = result["unit"]
```

输入温度单位 eV，质量密度单位 g/cm³。基本二维字段插值得到标量。
对于 element_mean_charge 等含元素维度的字段，保留 element 维度和坐标，
返回各元素的值；仅依赖一个参数轴的字段也可查询，另一方向视为常量。
全局材料组成等不含温度/密度维度的字段直接从原对象获取。

## EOS 曲线

```python
result = get_eos_curve(eos, "electron_pressure", mass_density=0.01)
temperature = result["coordinates"]["temperature"]
pressure = result["values"]

# 固定温度，按指定密度采样。
result = get_eos_curve(
    eos, "electron_pressure", temperature=100,
    samples=[0.001, 0.01, 0.1], coordinate_scale="log",
)
```

temperature/mass_density 必须且只能提供一个固定值。samples 为非空有限
一维数组，默认使用另一参数的原始坐标，保留给定顺序，不自动排序或去重。
附加维度位于采样维度之后，例如各元素电荷态的结果为 (temperature, element)。

## 不透明度光谱

```python
result = get_opacity_spectrum(
    opacity, "planck_absorption_opacity", temperature=500, mass_density=0.01,
    coordinate_scale="log",
)
energy_edges = result["coordinates"]["photon_energy_edge"]
group_values = result["values"]
```

字段必须具有 temperature、mass_density、energy_group 三个维度。
只插值温度和密度，Ng 个群值和 Ng+1 个能量边界保留原能群划分。
边界单位 eV，末边界为正无穷时也原样返回，不在能量方向插值或外推。

## 不透明度参数曲线

```python
# 固定密度，获取第零能群随温度变化的曲线。
result = get_opacity_curve(
    opacity, "rosseland_opacity", energy_group=0, mass_density=0.01,
)

# 灰量不指定能群。
result = get_opacity_curve(
    opacity, "gray_planck_opacity", temperature=100,
)
```

多群字段必须指定零基整数 energy_group，禁止负数索引及越界；灰字段
不接受该参数。结果 values 为一维数组。选中能群的编号保存在 coordinates，
能量上下边界保存在 metadata["photon_energy_interval"]，单位由
metadata["photon_energy_unit"] 给出。固定参数与 samples 的规则同 EOS 曲线。

## 流体点查询和线采样

```python
point = get_hydro_point(hydro, "electron_temperature", point=(0.01, 0.02))
temperature = point["values"].item()

line = get_hydro_line(
    hydro, "electron_temperature", start=(0.01, 0.02), end=(0.05, 0.02), num=300,
)
ax.plot(line["coordinates"]["x"], line["values"])
```

两者均支持一至三维网格的 `(cell,)` 数值标量场，直接返回采样点所在单元的
原始值，不进行空间插值。位置按 `hydro.coordinate_names` 的顺序给出，
长度单位 cm、角度单位 rad；一维位置写作 `(x,)`。

点查询的 `values` 为零维数组，`dims` 为 `()`，`cell_indices` 为所在单元的
整数索引。查询位置不在任何单元内（包括网格空缺）时抛出 `ValueError`。

线采样包含起终点，`num` 为至少 2 的整数，默认 200。`values` 为形状
`(num,)` 的遮罩数组，`dims` 为 `('sample',)`。网格外、空缺及非有限值被遮罩，
`cell_indices` 为各点所在单元的索引，无对应单元时为 -1。
`coordinates` 包含各方向的采样坐标及从 0 到 1 的无量纲 `sample`。
均匀采样不保证命中路径经过的所有细单元，可根据网格尺度增大 `num`。

单元上下边界均包含在内，共享边界或重叠区域取输入顺序中最后一个单元。
柱/球坐标下直接使用原坐标；线采样在坐标参数中线性连接，不转换为
笛卡尔空间的直线，也不自动处理角度周期。

## 二维流体网格

```python
result = get_hydro_mesh(hydro, "electron_temperature")

# 也可显式交换横纵方向。
result = get_hydro_mesh(hydro, "mass_density", axes=("y", "x"))
```

仅支持二维快照和维度为 `(cell,)` 的实数标量场。axes 默认采用网格坐标
顺序，也可提供包含两个坐标名的元组，分别表示横向、纵向。
返回内容包括：

| 键 | 含义 |
| --- | --- |
| `x_edges`, `y_edges` | 横、纵方向递增边界数组，长度分别为 Nx+1、Ny+1 |
| `values` | 形状为 `(Ny, Nx)` 的 NumPy 遮罩数组，保持原字段数值类型 |
| `axis_names` | `(横坐标名, 纵坐标名)` |
| `dims` | `(纵坐标名, 横坐标名)`，对应 values 的排列 |
| `coordinates` | 公共网格各方向的子单元中心坐标，与 values 维度长度一致 |
| `coordinate_units` | 按实际坐标名记录的单位，同时适用于边界和中心 |
| `metadata` | 整理方式、坐标系、快照时间、输入单元数、输出形状和来源信息 |

可由调用者直接绘图：

```python
image = ax.pcolormesh(
    result["x_edges"], result["y_edges"], result["values"], cmap="inferno",
)
```

函数收集所有原单元边界组成公共网格，将各原单元覆盖的区域填为其原值，
不进行数值插值或平滑。空缺区域以及源 NaN/Inf 使用遮罩。
输入应已经筛选为有效叶子单元；函数不检查 AMR 父子关系，重叠区域由后面的
输入单元覆盖前面的单元。公共网格可能比原始单元列表更大。
柱坐标、球坐标按原坐标平面整理，不转换为空间物理截面。

函数不修改输入，不绘图、不配置坐标范围。本阶段未实现 select_hydro_cells。

## EOS 与不透明度插值约定

- 默认 coordinate_scale="linear"，在原坐标上线性/双线性插值。
- coordinate_scale="log" 在温度、密度的自然对数坐标上计算权重，
  物理量本身不取对数。两个完整参数轴及实际查询坐标都必须为正数，
  因此含零温度的表只能使用 linear，不能自动删除零温度行。
- 默认 bounds="raise"，请求越界时报错；bounds="clip" 将坐标截取到
  边界，并保留请求坐标和实际坐标。log 模式检查的是截取后的实际坐标。
- 支持单点坐标轴。raise 模式只能查询该坐标，clip 模式返回该轴的唯一值。
- 不根据字段单位进行换算；参与加权的 NaN/Inf 会按 NumPy 运算传播，
  权重为零的端点不参与计算，不用缺失值污染精确网格点上的有效值。
- 当前不提供外插、能群转换或根据 EOS 推导缺失物理量的功能。
