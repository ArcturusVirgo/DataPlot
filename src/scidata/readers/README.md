# 文件读取接口

按文件格式分模块，按目标数据类型提供独立入口：

| 公开函数 | 返回对象 | 源格式 |
| --- | --- | --- |
| `read_cn4_eos` | `EosTable` | IONMIX4/CN4 的 EOS 部分 |
| `read_cn4_opacity` | `OpacityTable` | IONMIX4/CN4 的多群不透明度部分 |
| `read_tops_opacity` | `OpacityTable` | 预处理后的 TOPS 纯文本 |
| `read_flash_hydro` | `HydroSnapshot` | FLASH 固定块布局、单元中心 HDF5 |

```python
from scidata.readers import (
    read_cn4_eos,
    read_cn4_opacity,
    read_tops_opacity,
    read_flash_hydro,
)
```

读取层只负责解析、字段映射、必要单位转换及文中明确列出的推导，不插值、
不绘图。当前实现不依赖旧版 DataParser。所有入口的 `keep_raw` 默认 False：
标准量记录 source_name/source_unit 等元信息，需要原样保留的未映射源量放入
raw_fields；传入 True 时额外保留已映射的源数值。raw_fields 的数组已按新
数据对象维度排列，保留源物理量数值与单位，不是整个源文件的逐字副本。

固定材料组成的内部 `_add_composition` 要求显式指定源分数类型：
`fraction_type="number"` 表示数分数，`fraction_type="mass"` 表示质量分数。
输入先归一化，再根据原子量计算另一种分数；不根据分数和或数值猜测类型。
源分数和推导结果分别记录来源及转换操作。通用 `_normalize_fractions` 仅负责
检查和归一化，不区分分数类型。该全局一维组成接口不用于 FLASH 单元组分。

## CN4

```python
eos = read_cn4_eos(
    "./Al/al-imx-003.cn4", atomic_numbers=[13], atomic_weights=[26.9815385],
)
opacity = read_cn4_opacity(
    "./Al/al-imx-003.cn4", atomic_numbers=[13], atomic_weights=[26.9815385],
)
```

两个函数在 cn4.py 内共享文件头和固定宽度数值读取逻辑。EOS 入口只读取
前面的十二个二维表，不要求文件含完整的后续不透明度；不透明度入口跳过
这些表后读取能群边界及三种多群数据。没有返回两种对象的合并入口。

- 调用者提供原子序数和原子量 u；元素数量和顺序必须与文件头一致。
- 数分数归一化后用于组成描述，并由原子量计算质量分数。
- 源离子数密度转为质量密度，温度与光子能量保持 eV，不透明度保持 cm²/g。
- 源 EOS 压强的 J/cm³ 转为 dyn/cm²，比能的 J/g 转为 erg/g，
  热容和相关导数的能量因子也乘 1e7。
- `pion/pele` 映射为 `ion_pressure/electron_pressure`；`eion/eele` 映射为
  `specific_ion_internal_energy/specific_electron_internal_energy`。
- `cvion/cvele` 映射为对应的标准定容比热，`zbar` 映射为 mean_charge。
  单元素时可据此生成 element_mean_charge；多元素时不推测分元素电荷态。
- 温度、数密度导数使用有明确单位及求导信息的自定义字段保存，不转换求导变量。
- 三个源不透明度块分别映射为 rosseland_opacity、planck_absorption_opacity、
  planck_emission_opacity。当前不计算总压、总比能或灰不透明度。

支持具有显式温度、数密度网格及十二个 EOS 数值块的 IONMIX4；不支持
IONMIX1/IONMIX6 变体。数值采用 Fortran 4E12.6，兼容 D/d 指数。
格式和单位参考 [FLASH 官方 IONMIX 说明](https://flash.pas.rochester.edu/site/flashcode/user_support/flash_ug_devel/node149.html)。

## TOPS

```python
opacity = read_tops_opacity(
    "./Al/Al-Opacity-TOPS.tops",
    atomic_numbers=[13], atomic_weights=[26.9815385],
    last_group_edge=1e5,
)
```

TOPS 输出提供 Ng 个群下边界，因此 `last_group_edge` 是必须显式给出的
最后上边界，单位 eV。若未知，可由调用者明确传入 `float("inf")`。
与旧版的 last_group_edge_eV 参数不同，新接口统一使用 last_group_edge，
不自动用无穷大填充缺失信息。

- 读取温度、密度、材料组成和多群数据；灰表存在时读取灰量及电荷态信息。
- 温度和群下边界由 keV 转为 eV。密度为 g/cm³，不透明度为 cm²/g。
- 材料组成的原子序数和顺序须与调用参数一致。分别读取并归一化源数分数和
  质量分数，不以计算值替换源质量分数；根据原子量检查两者一致性，容许
  文本舍入误差（rtol=1e-4、atol=1e-6）。keep_raw=True 时保留两种未归一化
  的源数值。由数分数、原子量和密度推导离子数密度。
- 多群 Rosseland、Planck 列分别映射为 rosseland_opacity、
  planck_absorption_opacity；不自动生成缺失的 Planck 发射量。
- 灰表映射为 gray_rosseland_opacity、gray_planck_opacity、mean_charge 和
  mean_squared_charge。由调用者根据源文件说明解释灰 Planck 量。
- 数据块按文件中的温度、密度顺序读取，能群行下边界须与网格一致。

输入为预处理后的 UTF-8 纯文本，须保留网格、材料组成和不透明度表的标题
及数值行。读取时清理 BOM、空行及行首行尾空白，不根据文件扩展名切换解析方式。
纯文本读取只依赖 NumPy 和 Python 标准库。

## FLASH

FLASH 使用可选依赖 h5py，可通过项目的 flash 安装选项声明：

```powershell
.\.venv\Scripts\python.exe -m pip install -e ".[flash]"
```

```python
hydro = read_flash_hydro("./Other/lasslab_hdf5_plt_cnt_0013")
temperature = hydro["electron_temperature"]
centers = hydro.mesh.centers

# fields 使用 FLASH 原字段名；网格始终读取。
hydro = read_flash_hydro(
    "./Other/lasslab_hdf5_plt_cnt_0013", fields=["dens", "tele"], keep_raw=True,
)
source_temperature = hydro.raw_fields["tele"].values  # K
```

- 根据 node type=1 筛选叶子块，根据块内单元数裁掉可识别的对称 guard cells。
- 根据 bounding box 生成 CellMesh，level/block_id 存在 mesh 上，后者为源块
  数组的零基行号。按块顺序展平，块内 x 最快、y 次之、z 最慢。
- 支持一至三维笛卡尔、柱坐标和球坐标。FLASH 三维柱坐标的源方向 r,z,phi
  对应 CellMesh 的 r,z,theta 字段；速度分量也相应映射。
- 温度默认按 K 读取并转为 eV；定制输出可显式指定 temperature_unit="eV"。
  其余流体量按 CGS 读取，unitsystem 为 none/cgs 时采用这一约定。
- dens/temp/tele 等映射到完整的标准字段名称。未知量留在 raw_fields，
  单位未知时为空；不为名称相似的字段猜测单位。
- pres/eint/ener 原值始终留在 raw_fields。单温流体直接映射到材料量；
  多温流体在 prad/erad 可用时扣除辐射贡献后生成对应材料量。缺少必要分量时
  仅保留源值。检测到磁场输出或 MHD 标记时不生成材料 specific_total_energy。
- 同时选择 ye、sumy 时生成 mean_charge=ye/sumy，sumy<=0 时为 NaN。
- species 可显式提供纯元素质量分数字段到 (原子序数, 原子量 u) 的完整映射，
  然后生成 element 轴、mass_fraction、number_fraction。例如：
  `species={"cham": (2, 4.002602), "targ": (13, 26.9815386)}`。
  未提供映射时不猜测材料元素组成。
- 角点输出、极坐标、非固定块布局、缺少全局块的 split-file 暂不支持。

scidata.readers 导入时不加载 h5py，只有调用 FLASH 入口时才需要该依赖。
