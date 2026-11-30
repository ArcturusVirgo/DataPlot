"""参数表共用的插值和结果组织，不依赖 SciPy 或 Matplotlib。"""

import numpy as np


_PARAMETERS = ("temperature", "mass_density")


def _field(table, name):
    if name not in table.fields:
        raise KeyError(f"数据表中没有物理量 {name!r}")
    data = table.get_field(name)
    if not any(dim in data.dims for dim in _PARAMETERS):
        raise ValueError(f"{name} 不包含温度或质量密度维度，不能按状态查询")
    if not np.issubdtype(data.values.dtype, np.number) or np.iscomplexobj(data.values):
        raise ValueError(f"{name} 必须是实数物理量")
    return data


def _scalar(value, name):
    if np.iscomplexobj(value):
        raise ValueError(f"{name} 必须是有限实数标量")
    value = np.asarray(value, dtype=float)
    if value.ndim != 0 or not np.isfinite(value):
        raise ValueError(f"{name} 必须是有限实数标量")
    return float(value)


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


def _blend(lower, upper, weight):
    """线性加权；权重为零的端点不参与，避免 0*NaN 污染原始网格值。"""
    shape = np.broadcast_shapes(np.shape(lower), np.shape(upper), weight.shape)
    result = np.zeros(shape, dtype=float)
    term = np.zeros(shape, dtype=float)
    np.multiply(lower, 1 - weight, out=result, where=weight != 1)
    np.multiply(upper, weight, out=term, where=weight != 0)
    return result + term


def _interpolate(table, data, temperature, mass_density, coordinate_scale, bounds):
    if coordinate_scale not in ("linear", "log"):
        raise ValueError("coordinate_scale 应为 'linear' 或 'log'")
    if bounds not in ("raise", "clip"):
        raise ValueError("bounds 应为 'raise' 或 'clip'")
    requested = np.broadcast_arrays(temperature, mass_density)
    brackets = [
        _axis_weights(table[name], query, name, coordinate_scale, bounds)
        for name, query in zip(_PARAMETERS, requested)
    ]

    # 将参数维度移到前两维，其他维度（能群、元素等）保持原顺序。
    present = tuple(name for name in _PARAMETERS if name in data.dims)
    remaining = tuple(name for name in data.dims if name not in _PARAMETERS)
    order = tuple(data.dims.index(name) for name in (*present, *remaining))
    values = np.transpose(np.asarray(data.values, dtype=float), order)
    for axis, name in enumerate(_PARAMETERS):
        if name not in present:
            values = np.expand_dims(values, axis=axis)
            _, _, _, actual = brackets[axis]
            index = np.zeros(actual.shape, dtype=int)
            brackets[axis] = (index, index, np.zeros(actual.shape), actual)

    it0, it1, wt, actual_t = brackets[0]
    ir0, ir1, wr, actual_rho = brackets[1]
    trailing = (1,) * len(remaining)
    wt = np.asarray(wt).reshape(np.shape(wt) + trailing)
    wr = np.asarray(wr).reshape(np.shape(wr) + trailing)
    low_density = _blend(values[it0, ir0], values[it1, ir0], wt)
    high_density = _blend(values[it0, ir1], values[it1, ir1], wt)
    result = _blend(low_density, high_density, wr)
    return result, remaining, {"temperature": actual_t, "mass_density": actual_rho}


def _coordinate(value):
    value = np.asarray(value)
    return value.item() if value.ndim == 0 else value.copy()


def _result(table, name, data, values, dims, coordinates, requested, coordinate_scale, bounds):
    coordinates = {key: _coordinate(value) for key, value in coordinates.items()}
    for dim in dims:
        if dim not in coordinates:
            coordinates[dim] = table[dim].copy()
    return {
        "field": name,
        "values": np.array(values, copy=True),
        "dims": tuple(dims),
        "unit": data.unit,
        "description": data.description,
        "coordinates": coordinates,
        "coordinate_units": {key: table.get_field(key).unit for key in coordinates},
        "metadata": {
            "coordinate_scale": coordinate_scale,
            "bounds": bounds,
            "requested_coordinates": {key: _coordinate(value) for key, value in requested.items()},
            "field_metadata": dict(data.metadata),
            "source_filepath": table.metadata.get("filepath"),
        },
    }


def _get_point(table, field, temperature, mass_density, coordinate_scale, bounds):
    data = _field(table, field)
    temperature = _scalar(temperature, "temperature")
    mass_density = _scalar(mass_density, "mass_density")
    values, dims, coordinates = _interpolate(
        table, data, temperature, mass_density, coordinate_scale, bounds,
    )
    return _result(
        table, field, data, values, dims, coordinates,
        {"temperature": temperature, "mass_density": mass_density}, coordinate_scale, bounds,
    )


def _get_curve(table, field, temperature, mass_density, samples, coordinate_scale, bounds):
    if (temperature is None) == (mass_density is None):
        raise ValueError("temperature 和 mass_density 必须且只能指定一个固定值")
    data = _field(table, field)
    if temperature is None:
        varying, fixed, fixed_value = "temperature", "mass_density", mass_density
    else:
        varying, fixed, fixed_value = "mass_density", "temperature", temperature
    fixed_value = _scalar(fixed_value, fixed)
    if samples is None:
        samples = table[varying].copy()
    else:
        if np.iscomplexobj(samples):
            raise ValueError("samples 必须是非空、有限的实数一维数组")
        samples = np.asarray(samples, dtype=float)
    if samples.ndim != 1 or samples.size == 0 or not np.all(np.isfinite(samples)):
        raise ValueError("samples 必须是非空、有限的实数一维数组")
    requested = {varying: samples, fixed: fixed_value}
    values, remaining, actual = _interpolate(
        table, data, requested["temperature"], requested["mass_density"], coordinate_scale, bounds,
    )
    coordinates = {varying: actual[varying], fixed: actual[fixed][0]}
    result = _result(
        table, field, data, values, (varying, *remaining), coordinates, requested,
        coordinate_scale, bounds,
    )
    result["metadata"]["varying_axis"] = varying
    return result
