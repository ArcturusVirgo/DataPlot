"""演示读取 CN4 并绘制 EOS 曲线；坐标和布局由调用者设置。"""

from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import matplotlib.pyplot as plt

from scidata.plotting import plot_eos_curve
from scidata.readers import read_cn4_eos


if __name__ == "__main__":
    eos = read_cn4_eos(
        PROJECT_ROOT / "data" / "al-imx-003.cn4",
        atomic_numbers=[13],
        atomic_weights=[26.9815385],
    )
    density = 0.01  # g/cm^3，可修改为表格范围内的密度。
    temperature = 500.0  # eV，可修改为表格范围内的温度。
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)

    # 固定密度：叠加电子和离子压强随温度变化的曲线。
    lines = plot_eos_curve(
        axes[0], eos, "electron_pressure", mass_density=density,
        coordinate_scale="log", label="Electrons", color="tab:blue",
    )
    plot_eos_curve(
        axes[0], eos, "ion_pressure", "--", mass_density=density,
        coordinate_scale="log", label="Ions", color="tab:orange",
    )
    axes[0].set_xscale("log")
    axes[0].set_yscale("log")
    axes[0].set_xlabel("Temperature (eV)")
    axes[0].set_ylabel(r"Pressure (dyn/cm$^2$)")
    axes[0].set_title(rf"$\rho$ = {density:g} g/cm$^3$")
    axes[0].legend()

    # 固定温度：电子比内能随质量密度变化，返回对象可继续修改样式。
    energy_lines = plot_eos_curve(
        axes[1], eos, "specific_electron_internal_energy",
        temperature=temperature, coordinate_scale="log", color="tab:green",
    )
    energy_lines[0].set_linewidth(2)
    axes[1].set_xscale("log")
    axes[1].set_xlabel(r"Mass density (g/cm$^3$)")
    axes[1].set_ylabel("Electron specific internal energy (erg/g)")
    axes[1].set_title(f"T = {temperature:g} eV")

    for ax in axes:
        ax.grid(True, which="both", alpha=0.25)
    fig.suptitle("Al: CN4 EOS")
    plt.show()
