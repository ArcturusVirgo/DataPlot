"""流体空间场的网格数据整理，不依赖 Matplotlib。"""

import numpy as np


def get_hydro_mesh(hydro, field, *, axes=None):
    """将二维单元标量场整理为公共矩形网格，返回结果字典。

    axes 为 (横坐标名, 纵坐标名)，默认采用 CellMesh 的坐标顺序。
    返回 x_edges、y_edges 及形状为 (Ny, Nx) 的 values 遮罩数组，
    可直接交给 ax.pcolormesh。空缺和非有限值遮罩，不对物理量做插值。

    原单元按自身边界拆分，子区域保持原值，不修改输入。公共网格大小
    由所有单元边界决定，可能大于原 AMR 单元数。输入应为有效叶子单元；
    若有重叠，按输入顺序由后面的单元覆盖前面的单元。
    角坐标按自身坐标平面整理，不转换为笛卡尔物理截面。
    """
    if hydro.ndim != 2:
        raise ValueError("get_hydro_mesh 仅支持二维流体快照")
    if axes is None:
        axes = hydro.coordinate_names
    elif isinstance(axes, str):
        raise ValueError("axes 须为两个坐标名称，例如 ('x', 'y')")
    else:
        axes = tuple(axes)
    if (
        len(axes) != 2 or not all(isinstance(name, str) for name in axes)
        or set(axes) != set(hydro.coordinate_names)
    ):
        raise ValueError("axes 必须包含网格的两个不同坐标方向")
    if field not in hydro.fields:
        raise KeyError(f"流体快照中没有物理量 {field!r}")
    data = hydro.get_field(field)
    if data.dims != ("cell",) or data.values.shape != (hydro.cell_count,):
        raise ValueError(f"{field} 必须是维度为 ('cell',) 的单元标量场")
    if not np.issubdtype(data.values.dtype, np.number) or np.iscomplexobj(data.values):
        raise ValueError(f"{field} 必须是实数物理量")

    grid = []
    for name in axes:
        centers, widths = hydro.mesh.centers[name], hydro.mesh.widths[name]
        lower, upper = centers - widths / 2, centers + widths / 2
        if not np.all(np.isfinite(lower)) or not np.all(np.isfinite(upper)) or np.any(lower >= upper):
            raise ValueError(f"{name} 的单元边界须有限，且下边界小于上边界")
        edges = np.unique(np.concatenate((lower, upper)))
        grid.append((edges, np.searchsorted(edges, lower), np.searchsorted(edges, upper)))

    (x_edges, x_start, x_stop), (y_edges, y_start, y_stop) = grid
    values = np.ma.masked_all((len(y_edges) - 1, len(x_edges) - 1), dtype=data.values.dtype)
    for ix0, ix1, iy0, iy1, value in zip(x_start, x_stop, y_start, y_stop, data.values):
        values[iy0:iy1, ix0:ix1] = value
    values = np.ma.masked_invalid(values, copy=False)

    x_name, y_name = axes
    return {
        "field": field,
        "values": values,
        "dims": (y_name, x_name),
        "unit": data.unit,
        "description": data.description,
        "x_edges": x_edges,
        "y_edges": y_edges,
        "axis_names": tuple(axes),
        "coordinates": {
            x_name: x_edges[:-1] / 2 + x_edges[1:] / 2,
            y_name: y_edges[:-1] / 2 + y_edges[1:] / 2,
        },
        "coordinate_units": {name: hydro.mesh.units[name] for name in axes},
        "metadata": {
            "method": "cell_constant",
            "geometry": hydro.geometry,
            "time": hydro.time,
            "time_unit": "s",
            "input_cell_count": hydro.cell_count,
            "output_shape": values.shape,
            "field_metadata": dict(data.metadata),
            "source_filepath": hydro.metadata.get("filepath"),
        },
    }
