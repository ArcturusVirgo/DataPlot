当前项目已经配置了 `pyproject.toml`，可以把 `scidata` 安装到 Python 环境中，然后像使用 NumPy 一样导入。

**1. 安装到当前虚拟环境**

在项目根目录执行：

```powershell
cd F:\Project\Python\DataPlot
.\.venv\Scripts\python.exe -m pip install -e ".[flash,plot]"
```

这里：

- `-e` 表示可编辑安装，之后修改 `src/scidata` 中的代码，使用时便会加载修改后的源码。
- `flash` 安装读取 FLASH 所需的 `h5py`。
- `plot` 安装绘图所需的 `matplotlib`。

如果只使用 EOS、不透明度的数据读取与处理，可以仅安装：

```powershell
.\.venv\Scripts\python.exe -m pip install -e .
```

**2. 按功能导入**

目前的公开接口分布如下：

| 命名空间 | 用途 |
|---|---|
| `scidata.data` | 数据结构 |
| `scidata.readers` | 读取文件 |
| `scidata.processing` | 查询、插值、提取绘图数据 |
| `scidata.plotting` | 向用户传入的 `ax` 绘图 |

例如：

```python
from scidata.data import EosTable, OpacityTable, HydroSnapshot

from scidata.readers import (
    read_cn4_eos,
    read_cn4_opacity,
    read_flash_hydro,
)

from scidata.processing import get_eos_curve, get_hydro_mesh
from scidata.plotting import plot_eos_curve, plot_pcolormesh
```

安装后，直接导入 `scidata`，无须添加 `sys.path`，也不用写 `src.scidata`。

**3. 一个完整的读取、处理和绘图示例**

下面使用目前示例脚本中的 FLASH 文件路径：

```python
from pathlib import Path

import matplotlib.pyplot as plt

from scidata.readers import read_flash_hydro
from scidata.processing import get_hydro_mesh
from scidata.plotting import plot_pcolormesh

filepath = (
    Path(r"F:\Project\Python\DataPlot")
    / "data"
    / "lasslab_hdf5_plt_cnt_0013"
)

hydro = read_flash_hydro(filepath, fields=["dens", "tele"])

# 查看数据对象中的原始字段。
density = hydro["mass_density"]

# 获取绘图所需的数据，后续可以自行处理或绘制。
mesh_data = get_hydro_mesh(hydro, "electron_temperature")

# 也可以直接调用库提供的绘图函数。
fig, ax = plt.subplots()
image = plot_pcolormesh(
    ax, hydro, "electron_temperature", cmap="inferno",
)

ax.set_xlabel("x (cm)")
ax.set_ylabel("y (cm)")
ax.set_aspect("equal")
fig.colorbar(image, ax=ax, label="Electron temperature (eV)")

plt.show()
```

坐标范围、子图、色条、标题等仍然由调用脚本管理。

**4. 在其他项目中使用**

使用**另一个项目的 Python 环境**执行：

```powershell
python -m pip install -e "F:\Project\Python\DataPlot[flash,plot]"
```

随后该项目就能直接使用相同的导入方式。关键是：**安装库的 Python 环境，需要与运行脚本或编辑器选择的 Python 环境一致。**

现有的 [EOS 读取示例](F:/Project/Python/DataPlot/tests/demo_read_eos.py)、[不透明度绘图示例](F:/Project/Python/DataPlot/tests/demo_plot_opacity.py) 和 [流体绘图示例](F:/Project/Python/DataPlot/tests/demo_plot_hydro.py) 可以作为调用参考。