# 绘制 flash 计算结果中中轴线上的数据
from scidata.data import EosTable, OpacityTable, HydroSnapshot

from scidata.readers import (
    read_cn4_eos,
    read_cn4_opacity,
    read_flash_hydro,
)

from scidata.processing import get_eos_curve, get_hydro_mesh
from scidata.plotting import plot_eos_curve, plot_pcolormesh

import matplotlib.pyplot as plt

from scidata.processing import get_hydro_point, get_hydro_line

filepath = "F:/Project/Python/FLASHPlot/obj_20261116_VGroove_EFE_OT/lasslab_hdf5_plt_cnt_0056"


hydro = read_flash_hydro(filepath)

# 查看全部字段名。
print(hydro.list_fields())
print(hydro.time)

# 查询一个点。
point = get_hydro_point(
    hydro, "electron_temperature", point=(0.01, 0.02),
)
temperature = point["values"].item()

# 沿起终点之间采样，包含两个端点。
line = get_hydro_line(
    hydro, "electron_temperature",
    start=(-0.03, 0.02),
    end=(0.05, 0.02),
    num=300,
)


fig, ax = plt.subplots()
ax.plot(line["coordinates"]["x"], line["values"])

plt.show()
