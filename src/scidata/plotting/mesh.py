"""二维流体空间场绘图。"""

from ..processing import get_hydro_mesh


def plot_pcolormesh(ax, hydro, field, *args, axes=None, **kwargs):
    """绘制二维单元标量场，返回 ax.pcolormesh() 的 QuadMesh。

    axes 为 (横坐标名, 纵坐标名)，传给 get_hydro_mesh；默认使用网格顺序。
    *args、**kwargs 原样传给 ax.pcolormesh，不设置色阶、纵横比、范围、
    标签或 colorbar，不创建 Figure，不调用 show/savefig。
    """
    result = get_hydro_mesh(hydro, field, axes=axes)
    return ax.pcolormesh(result["x_edges"], result["y_edges"], result["values"], *args, **kwargs)
