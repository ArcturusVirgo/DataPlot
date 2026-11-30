"""参数表共用的查询和结果组织，坐标名称由领域接口传入。"""

import numpy as np

from ._interpolation import _interpolate


def _field(table, name):
    if name not in table.fields:
        raise KeyError(f"数据表中没有物理量 {name!r}")
    data = table.get_field(name)
    # 过滤掉非数值数据
    if not np.issubdtype(data.values.dtype, np.number):
        raise ValueError(f"{name} 必须是数值物理量")
    return data


def _scalar(value, name):
    value = np.asarray(value, dtype=float)
    if value.ndim != 0 or not np.isfinite(value):
        raise ValueError(f"{name} 必须是有限标量")
    return float(value)


def _coordinate(value):
    value = np.asarray(value)
    return value.item() if value.ndim == 0 else value.copy()


def _query_axes(table, data, requested):
    missing = set(requested) - set(table.axes)
    if missing:
        raise ValueError(f"数据表中没有查询轴: {sorted(missing)}")
    if not any(dim in requested for dim in data.dims):
        raise ValueError("物理量不包含任何查询维度，请直接从数据对象获取")
    return {name: table.axes[name].values for name in requested}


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


def _get_point(table, field, query, *, coordinate_scale="linear", bounds="raise"):
    """在指定的各参数标量坐标上查询，保留未查询维度。"""
    # 获取要插值的数据，返回的是 Field 对象
    data = _field(table, field)
    # 检查用于查询的数值是否合法
    requested = {name: _scalar(value, name) for name, value in query.items()}
    # 获取查询时用到的轴 网格
    axes = _query_axes(table, data, requested)
    # 开始插值
    values, dims, coordinates = _interpolate(
        data.values, data.dims, axes, requested, coordinate_scale=coordinate_scale, bounds=bounds,
    )
    return _result(
        table, field, data, values, dims, coordinates, requested, coordinate_scale, bounds,
    )


def _get_curve(
    table, field, *, fixed, varying, samples=None, coordinate_scale="linear", bounds="raise",
):
    """固定若干参数，沿调用者指定的一个参数轴采样。"""
    if varying in fixed:
        raise ValueError("变化轴不能同时作为固定参数")
    if varying not in table.axes:
        raise ValueError(f"数据表中没有变化轴 {varying!r}")
    
    # 获取要插值的数据，返回的是 Field 对象
    data = _field(table, field)
    if samples is None:
        # 如果没有指定采样点，使用原表的坐标
        samples = table[varying].copy()
    else:
        # 如果指定了采样点，检查其合法性
        samples = np.asarray(samples, dtype=float)
    if samples.ndim != 1 or samples.size == 0 or not np.all(np.isfinite(samples)):
        raise ValueError("samples 必须是非空、有限的一维数组")

    # 构造查询字典，包含变化轴的采样点和固定参数的标量值
    requested = {varying: samples, **{name: _scalar(value, name) for name, value in fixed.items()}}
    # 获取查询时用到的轴所对应的网格
    axes = _query_axes(table, data, requested)
    # 开始插值
    values, remaining, actual = _interpolate(
        data.values, data.dims, axes, requested, coordinate_scale=coordinate_scale, bounds=bounds,
    )
    coordinates = {varying: actual[varying], **{name: actual[name][0] for name in fixed}}
    result = _result(
        table, field, data, values, (varying, *remaining), coordinates, requested,
        coordinate_scale, bounds,
    )
    result["metadata"]["varying_axis"] = varying
    return result
