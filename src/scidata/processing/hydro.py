"""流体空间场的点查询、线采样和网格整理，不依赖 Matplotlib。"""

import numpy as np


def _scalar_field(hydro, field):
    if field not in hydro.fields:
        raise KeyError(f"流体快照中没有物理量 {field!r}")
    data = hydro.get_field(field)
    if data.dims != ("cell",) or data.values.shape != (hydro.cell_count,):
        raise ValueError(f"{field} 必须是维度为 ('cell',) 的单元标量场")
    if not np.issubdtype(data.values.dtype, np.number):
        raise ValueError(f"{field} 必须是数值物理量")
    return data


def _position(hydro, point):
    point = np.asarray(point, dtype=float)
    if point.shape != (hydro.ndim,) or not np.all(np.isfinite(point)):
        raise ValueError(f"坐标须按 {hydro.coordinate_names} 顺序提供 {hydro.ndim} 个有限数值")
    return point


def _locate_cells(hydro, points):
    """按原单元边界定位，重叠或共享边界时选择最后一个单元。"""
    lower, upper = hydro.mesh.lower_bounds, hydro.mesh.upper_bounds
    indices = np.full(len(points), -1, dtype=int)
    for i, point in enumerate(points):
        inside = np.ones(hydro.cell_count, dtype=bool)
        for name, coordinate in zip(hydro.coordinate_names, point):
            inside &= (lower[name] <= coordinate) & (coordinate <= upper[name])
        matches = np.flatnonzero(inside)
        if matches.size:
            indices[i] = matches[-1]
    return indices


def _sample_result(hydro, field, data, values, dims, coordinates, cell_indices):
    return {
        "field": field,
        "values": values,
        "dims": dims,
        "unit": data.unit,
        "description": data.description,
        "coordinates": coordinates,
        "coordinate_units": dict(hydro.mesh.units),
        "cell_indices": cell_indices,
        "metadata": {
            "method": "cell_constant",
            "geometry": hydro.geometry,
            "time": hydro.time,
            "time_unit": "s",
            "field_metadata": dict(data.metadata),
            "source_filepath": hydro.metadata.get("filepath"),
        },
    }


def get_hydro_point(hydro, field, point):
    """获取指定位置所在单元的标量值，返回结果字典，不做空间插值。

    point 按 hydro.coordinate_names 顺序给出，例如二维 (x, y)，
    一维也使用 (x,)；单位沿用网格（长度 cm、角度 rad）。
    支持一至三维网格，柱/球坐标直接使用原坐标，不转换为笛卡尔坐标。

    values 为独立的零维数组，cell_indices 为所在单元的整数索引。
    单元边界包含两端，共享边界或重叠区域取输入顺序中最后一个单元，
    与 get_hydro_mesh 的覆盖顺序一致。位置在网格外或空缺区域时抛出 ValueError。
    """
    data = _scalar_field(hydro, field)
    point = _position(hydro, point)
    index = int(_locate_cells(hydro, point[None, :])[0])
    if index == -1:
        raise ValueError(f"查询位置 {tuple(point)} 不在任何网格单元内")
    return _sample_result(
        hydro, field, data, np.array(data.values[index], copy=True), (),
        {name: float(value) for name, value in zip(hydro.coordinate_names, point)},
        index,
    )


def get_hydro_line(hydro, field, start, end, *, num=200):
    """在起点和终点之间均匀采样单元标量场，返回结果字典。

    start、end 的坐标顺序和单位同 get_hydro_point。num 为采样点数，
    至少为 2，包含两个端点；两端相同时返回重复的点查询值。
    每个采样位置取所在单元的原值，不进行空间插值，也不保证采到所有
    穿过的细网格单元；需要更高分辨率时增大 num。

    values 为形状 (num,) 的遮罩数组，网格外、空缺区域和非有限值被遮罩。
    cell_indices 记录各采样点的单元索引，未落入任何单元的位置为 -1。
    coordinates 包含各方向的采样坐标及无量纲 sample（从 0 到 1），
    dims 为 ('sample',)。共享边界和重叠区域的规则同 get_hydro_point。

    采样路径为 start + sample * (end - start)。笛卡尔坐标下是物理直线；
    柱/球坐标下仅在原坐标参数中线性连接，不代表笛卡尔空间中的直线，
    角坐标也不自动跨越周期边界。
    """
    data = _scalar_field(hydro, field)
    start, end = _position(hydro, start), _position(hydro, end)
    if not isinstance(num, (int, np.integer)) or num < 2:
        raise ValueError("num 必须是至少为 2 的整数")
    samples = np.linspace(0.0, 1.0, num)
    points = (1 - samples[:, None]) * start + samples[:, None] * end
    indices = _locate_cells(hydro, points)
    valid = indices >= 0
    values = np.ma.masked_all(num, dtype=data.values.dtype)
    values[valid] = data.values[indices[valid]]
    values = np.ma.masked_invalid(values, copy=False)
    coordinates = {
        name: points[:, i].copy() for i, name in enumerate(hydro.coordinate_names)
    }
    coordinates["sample"] = samples
    result = _sample_result(
        hydro, field, data, values, ("sample",), coordinates, indices,
    )
    result["coordinate_units"]["sample"] = "1"
    return result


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
    data = _scalar_field(hydro, field)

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
