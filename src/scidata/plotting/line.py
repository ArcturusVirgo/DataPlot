"""EOS 参数曲线、不透明度参数曲线和多群光谱绘图。"""

from ..processing import get_eos_curve, get_opacity_curve, get_opacity_spectrum


def plot_eos_curve(
    ax, eos, field, *args, temperature=None, mass_density=None, samples=None,
    coordinate_scale="linear", bounds="raise", **kwargs,
):
    """提取并绘制 EOS 曲线，返回 ax.plot() 的 Line2D 列表。

    温度和密度必须且只能固定一个，提取选项交给 get_eos_curve。
    *args、**kwargs 原样传给 ax.plot；二维数值数组按列绘制多条曲线。
    不设置标题、标签、范围、图例或坐标尺度，不调用 show/savefig。
    """
    result = get_eos_curve(
        eos, field, temperature=temperature, mass_density=mass_density, samples=samples,
        coordinate_scale=coordinate_scale, bounds=bounds,
    )
    axis = result["metadata"]["varying_axis"]
    return ax.plot(result["coordinates"][axis], result["values"], *args, **kwargs)


def plot_opacity_curve(
    ax, opacity, field, *args, energy_group=None, temperature=None, mass_density=None,
    samples=None, coordinate_scale="linear", bounds="raise", **kwargs,
):
    """绘制指定能群或灰不透明度的参数曲线，返回 Line2D 列表。

    提取选项交给 get_opacity_curve。多群字段须指定零基 energy_group，
    灰字段不接受该参数；温度和密度必须且只能固定一个。
    *args、**kwargs 原样传给 ax.plot，不额外配置 Axes 或创建图例。
    """
    result = get_opacity_curve(
        opacity, field, energy_group=energy_group, temperature=temperature,
        mass_density=mass_density, samples=samples,
        coordinate_scale=coordinate_scale, bounds=bounds,
    )
    axis = result["metadata"]["varying_axis"]
    return ax.plot(result["coordinates"][axis], result["values"], *args, **kwargs)


def plot_opacity_spectrum(
    ax, opacity, field, temperature, mass_density, *,
    coordinate_scale="linear", bounds="raise", **kwargs,
):
    """按原能群边界绘制阶梯光谱，返回 ax.stairs() 的 StepPatch。

    提取选项交给 get_opacity_spectrum，**kwargs 原样传给 ax.stairs。
    不设置 baseline、坐标尺度或图例，相关显示行为由调用者控制。
    """
    result = get_opacity_spectrum(
        opacity, field, temperature, mass_density,
        coordinate_scale=coordinate_scale, bounds=bounds,
    )
    return ax.stairs(result["values"], result["coordinates"]["photon_energy_edge"], **kwargs)
