"""不透明度光谱及指定能群/灰量的参数曲线提取。"""

import numpy as np

from ._query import _field, _get_curve, _get_point


def get_opacity_spectrum(
    opacity, field, temperature, mass_density, *, coordinate_scale="linear", bounds="raise",
):
    """提取指定状态下的多群不透明度，返回包含能群和边界的结果字典。

    仅沿温度 (eV)、质量密度 (g/cm^3) 插值，不改变原能群划分。
    coordinates['photon_energy_edge'] 是 Ng+1 个 eV 边界，允许最后为正无穷。
    values 为 Ng 个群值，单位沿用原字段。
    """
    data = _field(opacity, field)
    if set(data.dims) != {"temperature", "mass_density", "energy_group"}:
        raise ValueError("光谱提取要求字段包含且仅包含温度、质量密度和能群维度")
    result = _get_point(
        opacity, field, {"temperature": temperature, "mass_density": mass_density},
        coordinate_scale=coordinate_scale, bounds=bounds,
    )
    result["coordinates"]["photon_energy_edge"] = opacity.photon_energy_edges.copy()
    result["coordinate_units"]["photon_energy_edge"] = opacity.get_field("photon_energy_edge").unit
    return result


def get_opacity_curve(
    opacity, field, *, energy_group=None, temperature=None, mass_density=None,
    samples=None, coordinate_scale="linear", bounds="raise",
):
    """提取指定能群或灰量随温度/密度变化的曲线，返回结果字典。

    多群字段必须提供零基整数 energy_group，灰字段不接受能群参数。
    temperature/mass_density 必须且只能固定一个；samples 为变化轴采样点。
    """
    data = _field(opacity, field)
    dims = set(data.dims)
    if dims == {"temperature", "mass_density", "energy_group"}:
        if isinstance(energy_group, (bool, np.bool_)) or not isinstance(energy_group, (int, np.integer)):
            raise ValueError("多群字段须指定零基整数 energy_group")
        energy_group = int(energy_group)
        if not 0 <= energy_group < opacity.energy_group_count:
            raise ValueError(f"energy_group 须位于 [0, {opacity.energy_group_count - 1}]")
    elif dims == {"temperature", "mass_density"}:
        if energy_group is not None:
            raise ValueError("灰字段不接受 energy_group 参数")
    else:
        raise ValueError("曲线提取仅支持二维灰字段或三维多群字段")

    if (temperature is None) == (mass_density is None):
        raise ValueError("temperature 和 mass_density 必须且只能指定一个固定值")
    if temperature is None:
        fixed, varying = {"mass_density": mass_density}, "temperature"
    else:
        fixed, varying = {"temperature": temperature}, "mass_density"
    result = _get_curve(
        opacity, field, fixed=fixed, varying=varying, samples=samples,
        coordinate_scale=coordinate_scale, bounds=bounds,
    )
    if energy_group is not None:
        result["values"] = result["values"][:, energy_group].copy()
        result["dims"] = (result["dims"][0],)
        result["coordinates"]["energy_group"] = energy_group
        result["metadata"]["requested_coordinates"]["energy_group"] = energy_group
        edges = opacity.photon_energy_edges[energy_group:energy_group + 2]
        result["metadata"]["photon_energy_interval"] = edges.copy()
        result["metadata"]["photon_energy_unit"] = opacity.get_field("photon_energy_edge").unit
    return result
