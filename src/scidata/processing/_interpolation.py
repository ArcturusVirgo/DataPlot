"""仅依赖 NumPy 的多维参数网格插值，不绑定具体物理量或数据容器。"""

from itertools import product

import numpy as np


def _axis_weights(grid, requested, name, coordinate_scale, bounds):
    grid = np.asarray(grid, dtype=float)
    requested = np.asarray(requested, dtype=float)
    if (
        grid.ndim != 1 or grid.size == 0 or not np.all(np.isfinite(grid))
        or np.any(np.diff(grid) <= 0)
    ):
        raise ValueError(f"{name} 坐标必须非空、有限、严格递增")
    if not np.all(np.isfinite(requested)):
        raise ValueError(f"{name} 查询坐标必须有限")
    if bounds == "raise" and np.any((requested < grid[0]) | (requested > grid[-1])):
        raise ValueError(f"{name} 超出数据范围 [{grid[0]}, {grid[-1]}]")
    actual = np.clip(requested, grid[0], grid[-1])
    if coordinate_scale == "log":
        if np.any(grid <= 0) or np.any(actual <= 0):
            raise ValueError(f"对数插值要求 {name} 的整个坐标轴和实际查询坐标均为正数")
        axis, query = np.log(grid), np.log(actual)
    else:
        axis, query = grid, actual

    if grid.size == 1:
        index = np.zeros(actual.shape, dtype=int)
        return index, index, np.zeros(actual.shape), actual
    lower = np.clip(np.searchsorted(axis, query, side="right") - 1, 0, grid.size - 2)
    upper = lower + 1
    weight = (query - axis[lower]) / (axis[upper] - axis[lower])
    return lower, upper, weight, actual


def _interpolate(values, dims, axes, query, *, coordinate_scale="linear", bounds="raise"):
    """在调用者指定的坐标轴上执行多线性插值。

    values 为实数数组，
    dims 按数组维度顺序给出名称。axes 是 {维度名:一维坐标数组}，
    query 是 {查询维度名: 标量或可广播的数组}，且不能为空。

    只有 query 指定的维度参与插值，其余维度按原顺序完整保留。

    返回 (数值数组, 保留维度名称, 实际查询坐标)。数值形状为查询数组的
    广播形状加保留维度的形状。查询轴不在 dims 中时，该方向按常量处理，
    但仍检查该坐标的边界与取对数条件。
    """
    # 检查插值坐标类型
    if coordinate_scale not in ("linear", "log"):
        raise ValueError("coordinate_scale 应为 'linear' 或 'log'")
    # 检查插值边界行为
    if bounds not in ("raise", "clip"):
        raise ValueError("bounds 应为 'raise' 或 'clip'")
    
    values = np.asarray(values)
    dims = (dims,) if isinstance(dims, str) else tuple(dims)
    if any(not isinstance(dim, str) or not dim.strip() for dim in dims):
        raise ValueError("维度名称必须是非空字符串")
    if values.ndim != len(dims) or len(set(dims)) != len(dims):
        raise ValueError("dims 须与数组维数一致且名称不重复")
    if not np.issubdtype(values.dtype, np.number):
        raise ValueError("插值数组必须为数值数组")
    names = tuple(query)
    if not names:
        raise ValueError("query 至少须指定一个查询坐标")
    if any(not isinstance(name, str) or not name.strip() for name in names):
        raise ValueError("查询维度名称必须是非空字符串")
    missing = set(names) - set(axes)
    if missing:
        raise ValueError(f"缺少查询轴的坐标: {sorted(missing)}")
    requested = np.broadcast_arrays(*(np.asarray(query[name], dtype=float) for name in names))
    brackets = {
        name: _axis_weights(axes[name], coordinate, name, coordinate_scale, bounds)
        for name, coordinate in zip(names, requested)
    }

    # 将参与插值的维度移到前面，其余维度保持原顺序。
    present = tuple(dim for dim in dims if dim in query)
    remaining = tuple(dim for dim in dims if dim not in query)
    for dim in present:
        if np.size(axes[dim]) != values.shape[dims.index(dim)]:
            raise ValueError(f"{dim} 坐标长度与数组对应维度不一致")
    order = tuple(dims.index(dim) for dim in (*present, *remaining))
    values = np.transpose(np.asarray(values, dtype=float), order)
    query_shape = requested[0].shape
    result = np.zeros(query_shape + values.shape[len(present):], dtype=float)
    trailing = (1,) * len(remaining)

    # 对各查询维度的相邻端点组合加权；权重为零的端点不参与，避免 0*NaN。
    for corner in product((0, 1), repeat=len(present)):
        indices = []
        weight = np.ones(query_shape, dtype=float)
        for name, side in zip(present, corner):
            lower, upper, fraction, _ = brackets[name]
            indices.append(upper if side else lower)
            weight *= fraction if side else 1 - fraction
        weight = weight.reshape(query_shape + trailing)
        contribution = np.zeros_like(result)
        np.multiply(values[tuple(indices)], weight, out=contribution, where=weight != 0)
        result += contribution

    return result, remaining, {name: brackets[name][3] for name in names}
