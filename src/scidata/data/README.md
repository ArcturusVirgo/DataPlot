# 科学数据模型

公开接口为 `from scidata.data import Field, Dataset, CellMesh, HydroSnapshot, EosTable, OpacityTable`。
项目使用 src 布局，可在项目根目录执行：

```powershell
.\.venv\Scripts\python.exe -m pip install -e .
```

当前实现流体模型、EOS 和不透明度参数表及其共用基础类，依赖 NumPy。

| 对象 | 职责 |
| --- | --- |
| `Field` | 保存数组、维度、单位、说明和 metadata，复制输入数组 |
| `Dataset` | 管理 axes、fields、raw_fields、metadata，检查维度和数组形状 |
| `CellMesh` | 保存单元中心、完整宽度、坐标系及可选 AMR 来源标签 |
| `HydroSnapshot` | 将一个 CellMesh 与单个时刻的流体物理量关联 |
| `EosTable` | 以温度和质量密度为坐标保存固定材料组成的 EOS 参数表 |
| `OpacityTable` | 以温度、质量密度和光子能群保存多群及灰不透明度 |

## 网格与物理量

`CellMesh(centers, widths, geometry=..., level=..., block_id=...)` 的中心、
宽度都使用 `{坐标名: 一维数组}`，每个数组长度等于总单元数。支持：

- 笛卡尔：`(x)`、`(x, y)`、`(x, y, z)`。
- 柱坐标：`(r)`、`(r, z)`、`(r, theta, z)`；theta 为方位角。
- 球坐标：`(r)`、`(r, theta)`、`(r, theta, phi)`。

长度单位 cm，角度单位 rad。`mesh.centers`、`mesh.widths` 为只读映射，
其数组及可选的 `level`、`block_id` 数组为只读；构建新网格应创建新对象。
`lower_bounds`、`upper_bounds` 返回各方向的单元边界数组，`units` 返回单位。
规则网格和 AMR 叶子单元采用同一表示，不保存完整 AMR 树、不检查单元重叠。
叶子单元筛选和 ghost cells 去除由后续读取层负责。

`HydroSnapshot(mesh, time=..., metadata=...)` 创建时即绑定网格；时间为秒，
未知时为 None。`time` 属性可重新设置，并同步保存到 metadata。
读取物理量使用 `snapshot["mass_density"]`，读取完整字段使用
`snapshot.get_field("mass_density")`，读取位置使用 `snapshot.mesh.centers["x"]`。

| 字段 | 维度 | 单位/含义 |
| --- | --- | --- |
| `mass_density` | `(cell,)` | g/cm³ |
| `temperature` | `(cell,)` | eV，材料温度 |
| `electron_temperature`, `ion_temperature`, `radiation_temperature` | `(cell,)` | eV |
| `velocity_x/y/z/r/theta/phi` | `(cell,)` | 各速度字段单位 cm/s；角向分量是物理速度，不是角速度 |
| `material_pressure`, `electron_pressure`, `ion_pressure`, `radiation_pressure` | `(cell,)` | dyn/cm² |
| `specific_internal_energy`, `specific_total_energy` | `(cell,)` | erg/g，材料比内能、材料比总能 |
| `specific_ion_internal_energy`, `specific_electron_internal_energy`, `specific_radiation_energy` | `(cell,)` | erg/g，各分量均以总流体质量为基准 |
| `mean_charge` | `(cell,)` | 无量纲，总平均电荷态 |
| `atomic_number`, `atomic_weight` | `(element,)` | 原子序数、原子量 u |
| `mass_fraction`, `number_fraction`, `element_mean_charge` | `(cell, element)` | 无量纲 |

材料压力不含辐射压；材料比总能为材料比内能加比动能，不含辐射能和磁能。
材料内能所含组分应在字段 description/metadata 中说明。
标准字段自动补充并检查单位和维度；自定义字段需显式传入 dims 和 unit。
容器不进行单位转换、插值、组分归一化或物理量推导，也不填补缺失字段。
未知单位使用空字符串，无量纲使用 `"1"`。

## 标准字段与源字段

所有 Dataset 子类均可使用 `list_fields()` 查看当前对象中已有的字段：

```python
hydro.list_fields()                  # 全部标准/自定义字段名称
hydro.list_fields(dims=("cell",))     # 筛选单元标量场，也可传 dims="cell"
eos.list_fields()                    # EOS 数据中已有的字段
opacity.list_fields()                # 不透明度数据中已有的字段
```

返回独立的名称列表，顺序与字段添加顺序一致，不包含坐标轴及 `raw_fields`。
`dims` 按维度及排列顺序精确匹配，未匹配到时返回空列表；仅检查维度，
具体处理函数仍可能对数值类型等有额外要求。字段单位、说明等通过
`get_field(name)` 查看。

标准字段和自定义物理量位于 `fields`，需要原样保留的源字段位于
`raw_fields`，两者允许同名。源字段也应按本对象的 cell/element 等维度
排列；raw_fields 不是源文件内部任意形状数据的完整镜像。

```python
snapshot.add_field("electron_temperature", temperatures_eV,
                   metadata={"source_name": "tele", "source_unit": "K"})
snapshot.add_raw_field("tele", temperatures_K, dims=("cell",), unit="K")

snapshot["electron_temperature"]       # NumPy 数组，eV
snapshot.raw_fields["tele"].values     # 源数值，K
```

元素信息使用 `set_elements(atomic_numbers, atomic_weights)` 初始化，组分
使用 add_field 保存；元素列表是全局的，各单元的组分可以不同。
额外维度可以通过 add_axis 定义。

## EOS 参数表

构造接口为 `EosTable(temperature, mass_density, metadata=...)`，创建时设置
两个参数轴，无须空间网格。温度单位 eV，质量密度单位 g/cm³；两者必须是
非空、有限、严格递增的一维数组，允许单点坐标轴。温度允许为零，密度须为正。
数据层不自动排序、插值或执行对数运算。

标准字段通过 `add_field(name, values)` 自动补充维度和单位，并检查形状。
元素信息使用 `set_elements(atomic_numbers, atomic_weights)` 设置；未知元素
组成时可以先仅保存二维 EOS 场，元素相关字段需要先初始化 element 维度。

| 字段 | 维度 | 单位/含义 |
| --- | --- | --- |
| `material_pressure`, `electron_pressure`, `ion_pressure` | `(temperature, mass_density)` | dyn/cm² |
| `specific_internal_energy`, `specific_electron_internal_energy`, `specific_ion_internal_energy` | `(temperature, mass_density)` | erg/g |
| `specific_heat_capacity_at_constant_volume` 及其 electron/ion 分量 | `(temperature, mass_density)` | erg/g/eV，分量完整名称见 STANDARD_FIELDS |
| `mean_charge` | `(temperature, mass_density)` | 总平均电荷态 |
| `element_mean_charge` | `(temperature, mass_density, element)` | 各元素平均电荷态 |
| `ion_number_density` | `(mass_density,)` | cm⁻³，固定组成下的离子数密度 |
| `electron_number_density` | `(temperature, mass_density)` | cm⁻³ |
| `atomic_number`, `atomic_weight` | `(element,)` | 原子序数、原子量 u |
| `mass_fraction`, `number_fraction` | `(element,)` | 全局材料组分，无量纲 |

材料压力和材料比内能不含辐射贡献；各分量的比能与比热均以总材料质量为基准。
热容以温度的 eV 数值为自变量，不能将单位为 erg/g/K 的源值直接添加为标准字段。
压强导数、能量导数等可用显式 dims/unit 的自定义字段保存，并在 metadata 中
说明求导变量和保持不变的条件；源值也可存入 raw_fields。

数据访问沿用 Dataset：`eos["electron_pressure"]` 获取数组，
`eos.get_field("electron_pressure")` 获取完整字段。`sizes` 提供各轴长度，
另有 `temperature_count`、`mass_density_count`、`element_count` 便捷属性。
本类不计算组分转换、电子密度或电荷态，不从总量推测缺失分量。

## 不透明度参数表

构造接口为 `OpacityTable(temperature, mass_density, photon_energy_edges, metadata=...)`。
温度和质量密度遵循 EosTable 的参数轴约定，不使用 CellMesh。

`energy_group` 是从零开始的无量纲能群编号，`photon_energy_edge` 是 eV 单位的
边界坐标。Ng 个能群对应 Ng+1 个边界；边界至少两个，非负、严格递增。
只有最后一个边界允许由调用者显式设为正无穷，不自动补造源文件缺失的边界。
`photon_energy_edges` 属性返回边界数组，`energy_group_count` 返回能群数。

| 字段 | 维度 | 单位/含义 |
| --- | --- | --- |
| `rosseland_opacity` | `(temperature, mass_density, energy_group)` | cm²/g，Rosseland 多群不透明度 |
| `planck_absorption_opacity` | `(temperature, mass_density, energy_group)` | cm²/g，Planck 吸收多群不透明度 |
| `planck_emission_opacity` | `(temperature, mass_density, energy_group)` | cm²/g，Planck 发射多群不透明度 |
| `gray_rosseland_opacity`, `gray_planck_opacity` | `(temperature, mass_density)` | cm²/g，灰不透明度 |
| `mean_charge`, `mean_squared_charge` | `(temperature, mass_density)` | 平均电荷态、电荷态平方的平均值 |
| `element_mean_charge` | `(temperature, mass_density, element)` | 各元素平均电荷态 |
| `ion_number_density` | `(mass_density,)` | cm⁻³ |
| `atomic_number`, `atomic_weight` | `(element,)` | 原子序数、原子量 u |
| `mass_fraction`, `number_fraction` | `(element,)` | 全局材料组分，无量纲 |

`planck_emission_opacity` 表示单位为 cm²/g 的不透明度，不是辐射发射率。
灰 Planck 量的具体定义由源文件决定，应在字段 description/metadata 中说明。
数据层不将吸收与发射系数互相填充，不从多群数据推导灰量，也不按群宽计算积分。

字段管理与 EosTable 一致：`add_field()` 对标准量补充维度和单位，自定义量
显式传入 dims/unit，`set_elements()` 初始化元素列表。未知组成时可不设置元素。
源字段由 `add_raw_field()` 保存，维度应与对象坐标一致；不同源的能群不在此层
自动对齐。另提供 `temperature_count`、`mass_density_count`、`element_count` 属性。

文件读取接口位于 `scidata.readers`，返回上述新数据对象，详见
[读取层说明](../readers/README.md)。EOS 和不透明度的状态查询、曲线和光谱
提取及流体的二维公共网格整理位于 `scidata.processing`，详见
[处理层说明](../processing/README.md)。绘图接口位于 `scidata.plotting`，详见
[绘图层说明](../plotting/README.md)。新对象应使用新绘图接口。
