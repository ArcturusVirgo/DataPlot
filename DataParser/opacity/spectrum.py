
import numpy as np


def get_opacity_spectrum(opacity, temperature, density):
    """双线性插值获取指定温度、密度下的多群不透明度"""

    t = opacity["t"]
    rho = opacity["rho"]

    # 限制在网格范围内，不进行外插
    temperature = np.clip(temperature, t[0], t[-1])
    density = np.clip(density, rho[0], rho[-1])

    # 确定插值区间
    it = np.clip(np.searchsorted(t, temperature) - 1, 0, len(t) - 2)
    ir = np.clip(np.searchsorted(rho, density) - 1, 0, len(rho) - 2)

    # 插值权重
    # wt = (temperature - t[it]) / (t[it + 1] - t[it])
    # wr = (density - rho[ir]) / (rho[ir + 1] - rho[ir])
    wt = np.log(temperature / t[it]) / np.log(t[it + 1] / t[it])
    wr = np.log(density / rho[ir]) / np.log(rho[ir + 1] / rho[ir])

    spectrum = {
        "temperature": temperature,
        "density": density,
        "energy_edges": opacity["group_edge"]
    }

    names = (
        "kappa_rosseland",
        "kappa_planck_abs",
        "kappa_planck_emiss"
    )

    for name in names:
        if name in opacity.variables:
            data = opacity[name]

            # 四个相邻网格点，均为 (Ng,) 数组
            f00 = data[it,     ir,     :]
            f10 = data[it + 1, ir,     :]
            f01 = data[it,     ir + 1, :]
            f11 = data[it + 1, ir + 1, :]

            # 双线性插值
            spectrum[name] = (
                (1 - wt) * (1 - wr) * f00
                + wt * (1 - wr) * f10
                + (1 - wt) * wr * f01
                + wt * wr * f11
            )

    return spectrum
