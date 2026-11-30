"""IONMIX4/CN4 读取：EOS 与不透明度分别提供独立入口。"""

import numpy as np

from ..data import EosTable, OpacityTable
from ._common import ATOMIC_MASS_G, J_TO_ERG, _add_composition, _elements, _normalize_fractions


_EOS_NAMES = (
    "zbar", "dzdt", "pion", "pele", "dpidt", "dpedt",
    "eion", "eele", "cvion", "cvele", "deidn", "deedn",
)

# var_name : ( field_name, factor, unit, source_unit)
_EOS_SPECS = {
    "zbar": ("mean_charge", 1.0, "1", "1"),
    "dzdt": ("mean_charge_temperature_derivative", 1.0, "1/eV", "1/eV"),
    "pion": ("ion_pressure", J_TO_ERG, "dyn/cm^2", "J/cm^3"),
    "pele": ("electron_pressure", J_TO_ERG, "dyn/cm^2", "J/cm^3"),
    "dpidt": ("ion_pressure_temperature_derivative", J_TO_ERG, "dyn/cm^2/eV", "J/cm^3/eV"),
    "dpedt": ("electron_pressure_temperature_derivative", J_TO_ERG, "dyn/cm^2/eV", "J/cm^3/eV"),
    "eion": ("specific_ion_internal_energy", J_TO_ERG, "erg/g", "J/g"),
    "eele": ("specific_electron_internal_energy", J_TO_ERG, "erg/g", "J/g"),
    "cvion": ("specific_ion_heat_capacity_at_constant_volume", J_TO_ERG, "erg/g/eV", "J/g/eV"),
    "cvele": ("specific_electron_heat_capacity_at_constant_volume", J_TO_ERG, "erg/g/eV", "J/g/eV"),
    "deidn": (
        "specific_ion_internal_energy_ion_number_density_derivative",
        J_TO_ERG, "erg*cm^3/g", "J*cm^3/g",
    ),
    "deedn": (
        "specific_electron_internal_energy_ion_number_density_derivative",
        J_TO_ERG, "erg*cm^3/g", "J*cm^3/g",
    ),
}


def _read_values(stream, count, name):
    """读取一个 Fortran (4E12.6) 数值块，每个块从新的一行开始。"""
    values = []
    for _ in range((count + 3) // 4):
        line = stream.readline()
        if not line:
            raise ValueError(f"CN4 读取 {name} 时文件提前结束")
        line = line.rstrip("\r\n")
        try:
            values.extend(
                float(part.replace("D", "E").replace("d", "E"))
                for offset in range(0, len(line), 12)
                if (part := line[offset:offset + 12].strip())
            )
        except ValueError as error:
            raise ValueError(f"CN4 {name} 包含无效的固定宽度数值") from error
    if len(values) != count:
        raise ValueError(f"CN4 {name}: 需要 {count} 个值，实际读取 {len(values)} 个")
    return np.asarray(values, dtype=float)


def _read_header(stream, atomic_numbers, atomic_weights):
    numbers, weights = _elements(atomic_numbers, atomic_weights)
    line = stream.readline()
    try:
        # 温度密度点数
        nt, nr = int(line[:10]), int(line[10:20])
        # 原子序数
        file_numbers = np.array([int(value) for value in stream.readline()[21:].split()])
        # 组分数
        raw_fractions = np.array([
            float(value.replace("D", "E").replace("d", "E"))
            for value in stream.readline()[21:].split()
        ])
        # 群数
        group_tokens = stream.readline().split()
        if len(group_tokens) != 1:
            raise ValueError("仅支持 IONMIX4 的单整数能群头信息")
        # 群数
        ng = int(group_tokens[0])
    except (ValueError, IndexError) as error:
        raise ValueError("无法读取 CN4/IONMIX4 文件头") from error
    if nt <= 0 or nr <= 0 or ng < 0:
        raise ValueError("CN4 温度、密度点数须为正数，能群数不能为负数")
    if not np.array_equal(file_numbers, numbers):
        raise ValueError("提供的原子序数及其顺序与 CN4 文件不一致")
    
    # 归一化组分
    fractions = _normalize_fractions(raw_fractions, len(numbers))
    # 温度网格点
    temperature = _read_values(stream, nt, "temperature")
    # 数密度网格点
    nion = _read_values(stream, nr, "ion_number_density")
    # 质量密度网格点
    density = nion * np.dot(fractions, weights) * ATOMIC_MASS_G
    return {
        "nt": nt, "nr": nr, "ng": ng, "numbers": numbers, "weights": weights,
        "fractions": fractions, "raw_fractions": raw_fractions,
        "temperature": temperature, "mass_density": density, "nion": nion,
    }


def _add_material(table, header, keep_raw):
    """
    table: EosTable 或 OpacityTable
    header: _read_header() 返回的字典
    keep_raw: 是否保留源文件的原始数值
    """
    # 添加材料的 数分数 和 质量分数
    _add_composition(
        table, header["numbers"], header["weights"], header["fractions"],
        fraction_type="number", source_name="fracsp",
    )
    # 添加总的离子数密度字段
    table.add_field(
        "ion_number_density", header["nion"],
        metadata={"source_name": "nion", "source_unit": "cm^-3"},
    )
    # 添加原本的字段
    if keep_raw:
        table.add_raw_field("fracsp", header["raw_fractions"], ("element",), unit="1")
        table.add_raw_field("nion", header["nion"], ("mass_density",), unit="cm^-3")


def read_cn4_eos(filepath, atomic_numbers, atomic_weights, *, keep_raw=False) -> EosTable:
    """读取 CN4 的 EOS 部分，不要求文件具有完整的不透明度数据。

    atomic_numbers/atomic_weights 按文件元素顺序提供，原子量单位 u。
    压强及比能等从源文件的 J 单位转换到 CGS；keep_raw=True 时，额外
    保留未转换的源数值。导数作为有明确单位的自定义字段保存。
    """
    with open(filepath, encoding="ascii") as stream:
        # 读取文件头
        header = _read_header(stream, atomic_numbers, atomic_weights)
        # 读取数据表
        tables = {}
        for name in _EOS_NAMES:
            values = _read_values(stream, header["nt"] * header["nr"], name)
            tables[name] = values.reshape(header["nr"], header["nt"]).T

    # 至此，tables 中包含了 所有 EOS 数值表，形状为 (nt, nr)，对应温度和密度网格
    # header 中包含了温度、密度网格点及元素信息
    # 下面开始创建 EosTable 对象，并将各个字段添加进去
    eos = EosTable(
        header["temperature"], header["mass_density"],
        metadata={"filepath": str(filepath), "format": "CN4", "energy_group_count": header["ng"]},
    )

    # 添加 header 中包含的信息
    _add_material(eos, header, keep_raw)

    # 添加其他信息
    dims = ("temperature", "mass_density")
    for source, (target, factor, unit, source_unit) in _EOS_SPECS.items():
        metadata = {"source_name": source, "source_unit": source_unit, "conversion_factor": factor}
        if source in ("dzdt", "dpidt", "dpedt", "cvion", "cvele"):
            metadata.update({"with_respect_to": "temperature", "held_fixed": "ion_number_density"})
        elif source in ("deidn", "deedn"):
            metadata.update({"with_respect_to": "ion_number_density", "held_fixed": "temperature"})
        eos.add_field(target, tables[source] * factor, dims, unit=unit, metadata=metadata)
        if keep_raw:
            eos.add_raw_field(source, tables[source], dims, unit=source_unit)
    if eos.element_count == 1:
        eos.add_field(
            "element_mean_charge", tables["zbar"][:, :, None],
            metadata={"source_name": "zbar", "source_unit": "1", "single_element": True},
        )
    return eos


def read_cn4_opacity(filepath, atomic_numbers, atomic_weights, *, keep_raw=False) -> OpacityTable:
    """读取 CN4 的多群不透明度部分，跳过 EOS 数值块。

    源不透明度已经是 cm^2/g。返回 Rosseland、Planck 吸收和 Planck 发射
    三种字段；不会把其中一种填充为另一种。
    """
    with open(filepath, encoding="ascii") as stream:
        # 读取文件头
        header = _read_header(stream, atomic_numbers, atomic_weights)
        if header["ng"] == 0:
            raise ValueError("CN4 文件没有多群不透明度")
        for name in _EOS_NAMES:
            for _ in range((header["nt"] * header["nr"] + 3) // 4):
                if not stream.readline():
                    raise ValueError(f"CN4 跳过 EOS 字段 {name} 时文件提前结束")
        # 读取能群边界
        edges = _read_values(stream, header["ng"] + 1, "photon_energy_edges")

        # 创建 OpacityTable 对象
        opacity = OpacityTable(
            header["temperature"], header["mass_density"], edges,
            metadata={"filepath": str(filepath), "format": "CN4"},
        )
        # 添加材料信息
        _add_material(opacity, header, keep_raw)

        for source, target in (
            ("rosseland", "rosseland_opacity"),
            ("planck_absorb", "planck_absorption_opacity"),
            ("planck_emiss", "planck_emission_opacity"),
        ):
            values = _read_values(stream, header["nt"] * header["nr"] * header["ng"], source)
            values = values.reshape(header["ng"], header["nr"], header["nt"]).transpose(2, 1, 0)
            opacity.add_field(target, values, metadata={"source_name": source, "source_unit": "cm^2/g"})
            if keep_raw:
                opacity.add_raw_field(
                    source, values, ("temperature", "mass_density", "energy_group"), unit="cm^2/g",
                )
                
    return opacity
