"""演示读取 CN4 并绘制指定能群曲线和多群不透明度光谱。"""

from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import matplotlib.pyplot as plt

from scidata.plotting import plot_opacity_curve, plot_opacity_spectrum
from scidata.readers import read_cn4_opacity


if __name__ == "__main__":
    opacity = read_cn4_opacity(
        PROJECT_ROOT / "data" / "al-imx-003.cn4",
        atomic_numbers=[13],
        atomic_weights=[26.9815385],
    )
    density = 0.01  # g/cm^3
    temperature = 500.0  # eV
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)

    # 固定密度，绘制前两个能群的 Rosseland 不透明度随温度的变化。
    for group in range(min(2, opacity.energy_group_count)):
        plot_opacity_curve(
            axes[0], opacity, "rosseland_opacity",
            energy_group=group, mass_density=density,
            coordinate_scale="log", label=f"Group {group}",
        )
    axes[0].set_xlabel("Temperature (eV)")
    axes[0].set_ylabel(r"Rosseland opacity (cm$^2$/g)")
    axes[0].set_title(rf"$\rho$ = {density:g} g/cm$^3$")

    # 固定温度和密度，绘制三种不透明度的阶梯光谱。
    for field, label in (
        ("rosseland_opacity", "Rosseland"),
        ("planck_absorption_opacity", "Planck absorption"),
        ("planck_emission_opacity", "Planck emission"),
    ):
        patch = plot_opacity_spectrum(
            axes[1], opacity, field, temperature=temperature, mass_density=density,
            coordinate_scale="log", baseline=None, label=label,
        )
        patch.set_linewidth(1.5)
    axes[1].set_xlabel("Photon energy (eV)")
    axes[1].set_ylabel(r"Opacity (cm$^2$/g)")
    axes[1].set_title(rf"T = {temperature:g} eV, $\rho$ = {density:g} g/cm$^3$")

    # 插值坐标和显示坐标分别设置；图例由调用者创建。
    for ax in axes:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend()
    fig.suptitle("Al: CN4 opacity")
    plt.show()
