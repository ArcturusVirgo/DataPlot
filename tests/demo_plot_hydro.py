"""演示读取 FLASH 并绘制二维电子温度、质量密度。"""

from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from scidata.plotting import plot_pcolormesh
from scidata.readers import read_flash_hydro


if __name__ == "__main__":
    hydro = read_flash_hydro(
        PROJECT_ROOT / "data" / "lasslab_hdf5_plt_cnt_0013",
        fields=["dens", "tele"],
    )
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)

    temperature_image = plot_pcolormesh(
        axes[0], hydro, "electron_temperature", axes=("x", "y"),
        cmap="inferno", norm=LogNorm(), shading="flat", rasterized=True,
    )
    fig.colorbar(temperature_image, ax=axes[0], label="Electron temperature (eV)")
    axes[0].set_title("Electron temperature")

    density_image = plot_pcolormesh(
        axes[1], hydro, "mass_density", axes=("x", "y"),
        cmap="viridis", norm=LogNorm(), shading="flat", rasterized=True,
    )
    fig.colorbar(density_image, ax=axes[1], label=r"Mass density (g/cm$^3$)")
    axes[1].set_title("Mass density")

    # 显示范围、坐标标签、纵横比均在调用脚本中设置。
    lower, upper = hydro.mesh.lower_bounds, hydro.mesh.upper_bounds
    for ax in axes:
        ax.set_xlim(lower["x"].min(), upper["x"].max())
        ax.set_ylim(lower["y"].min(), upper["y"].max())
        ax.set_xlabel("x (cm)")
        ax.set_ylabel("y (cm)")
        ax.set_aspect("equal")
    fig.suptitle(f"FLASH: time = {hydro.time * 1e9:.5f} ns")
    plt.show()
