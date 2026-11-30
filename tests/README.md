# 数据读取与绘图演示

以下是普通使用脚本，演示数据读取和绘图，不含断言或测试框架。
脚本根据自身位置定位项目的 src 和输入文件，不要求预先安装 scidata。
FLASH 脚本需要当前 Python 环境中具有 h5py，绘图脚本需要 Matplotlib。

在项目根目录使用项目环境运行读取演示：

```powershell
.\.venv\Scripts\python.exe .\tests\demo_read_eos.py
.\.venv\Scripts\python.exe .\tests\demo_read_opacity.py
.\.venv\Scripts\python.exe .\tests\demo_read_flash.py
```

- EOS、不透明度均读取 `Al/al-imx-003.cn4`，分别返回 EosTable、OpacityTable。
- FLASH 读取 `Other/lasslab_hdf5_plt_cnt_0013`，返回 HydroSnapshot。
- 读取脚本只读取输入文件并输出基本信息，不绘图、不写入数据文件。

绘图演示：

```powershell
.\.venv\Scripts\python.exe .\tests\demo_plot_eos.py
.\.venv\Scripts\python.exe .\tests\demo_plot_opacity.py
.\.venv\Scripts\python.exe .\tests\demo_plot_hydro.py
```

| 脚本 | 覆盖接口与内容 |
| --- | --- |
| `demo_plot_eos.py` | plot_eos_curve：定密度压力曲线、定温度比内能曲线 |
| `demo_plot_opacity.py` | plot_opacity_curve、plot_opacity_spectrum：指定能群曲线和阶梯光谱 |
| `demo_plot_hydro.py` | plot_pcolormesh：FLASH 电子温度和密度图，调用者添加 colorbar |

EOS、不透明度绘图均读取 `Al/al-imx-003.cn4`，示例状态为 500 eV、0.01 g/cm³，
可在脚本中修改为表格范围内的其他值。流体图读取上述 FLASH 文件。
绘图脚本自行创建 Figure/Axes、设置标签、范围、图例和坐标尺度，最后调用
plt.show()，不自动保存文件。coordinate_scale="log" 控制参数插值；显示
对数坐标另用 set_xscale/set_yscale 设置。运行时需使用可显示窗口的 Matplotlib 后端。
