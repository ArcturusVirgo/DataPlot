"""读取预处理后的 TOPS 多群不透明度纯文本。"""

from pathlib import Path
import re

import numpy as np

from ..data import OpacityTable
from ._common import ATOMIC_MASS_G, _elements, _normalize_fractions


def _read_lines(filepath):
    """按 UTF-8 文本读取，去除 BOM、空行及行首行尾空白。"""
    text = Path(filepath).read_text(encoding="utf-8-sig")
    return [line.strip() for line in text.replace("\xa0", " ").splitlines() if line.strip()]


def _numbers(line):
    try:
        return np.array([float(token.replace("D", "E").replace("d", "E")) for token in line.split()])
    except ValueError as error:
        raise ValueError(f"TOPS 数值行无法解析: {line!r}") from error


def _find_line(lines, prefix):
    for index, line in enumerate(lines):
        if line.lower().startswith(prefix.lower()):
            return index
    raise ValueError(f"TOPS 缺少数据段: {prefix}")


def _read_grid(lines, prefix):
    index = _find_line(lines, prefix)
    counts = re.findall(r"\d+", lines[index])
    if not counts or int(counts[-1]) <= 0:
        raise ValueError(f"TOPS {prefix} 的网格点数无效")
    count = int(counts[-1])
    values = []
    while len(values) < count:
        index += 1
        if index >= len(lines):
            raise ValueError(f"TOPS 读取 {prefix} 时文件提前结束")
        values.extend(_numbers(lines[index]))
    if len(values) != count:
        raise ValueError(f"TOPS {prefix} 的网格点数与数值数量不一致")
    return np.asarray(values)


def read_tops_opacity(
    filepath, atomic_numbers, atomic_weights, *, last_group_edge, keep_raw=False,
) -> OpacityTable:
    """读取预处理后的 TOPS 纯文本，温度和光子能量由 keV 转为 eV。

    文本应保留网格、材料组成和不透明度表的标题及数值行。
    last_group_edge 为必须显式提供的最后一个能群上边界，单位 eV。
    未知时可明确传入 np.inf；不自动猜测缺失边界。元素信息按文件顺序提供，
    原子量单位 u。keep_raw=True 时保留读入的数分数、质量分数和物理量源值。
    """
    # 获得合法的原子序数和原子量
    numbers, weights = _elements(atomic_numbers, atomic_weights)

    lines = _read_lines(filepath)
    # 检查文件头的材料组成数量与提供的元素数量一致
    for line in lines[:5]:
        match = re.search(r"Number of materials\s*=\s*(\d+)", line, flags=re.IGNORECASE)
        if match and int(match.group(1)) != len(numbers):
            raise ValueError("提供的元素数量与 TOPS 文件的材料组成数量不一致")

    # 读取温度点
    temperature = _read_grid(lines, "Temperature grid used") * 1e3
    # 读取密度点
    density = _read_grid(lines, "Density grid used")
    # 读取光子能量群下边界
    lower_edges = _read_grid(lines, "Photon") * 1e3
    # 获取网格点数目
    nt, nr, ng = len(temperature), len(density), len(lower_edges)
    upper = np.asarray(last_group_edge, dtype=float)
    if upper.ndim != 0:
        raise ValueError("last_group_edge 必须是单位 eV 的标量")
    # 能群边界
    edges = np.append(lower_edges, upper)

    # 创建 OpacityTable
    opacity = OpacityTable(
        temperature, density, edges,
        metadata={"filepath": str(filepath), "format": "TOPS", "last_group_edge": float(upper)},
    )
    opacity.get_field("temperature").metadata.update({"source_unit": "keV", "conversion_factor": 1e3})
    opacity.get_field("photon_energy_edge").metadata.update({
        "source_unit": "keV", "conversion_factor": 1e3, "last_edge_from_argument": True,
    })

    # 获取材料信息所在行
    material_pos = _find_line(lines, "No. Fraction") + 1
    if material_pos + len(numbers) > len(lines):
        raise ValueError("TOPS 材料组成数据不完整")
    rows = [lines[material_pos + i].split() for i in range(len(numbers))]
    if any(len(row) < 3 for row in rows):
        raise ValueError("TOPS 材料行缺少数分数、质量分数或原子序数")
    # TOPS 文件中读取到的原子序数
    file_numbers = np.array([int(row[2]) for row in rows])
    if not np.array_equal(file_numbers, numbers):
        raise ValueError("提供的原子序数及顺序与 TOPS 文件不一致")
    
    # 读取数分数和质量分数，归一化并检查一致性
    # 原始的 数分数 和 质量分数
    raw_fractions = np.array([float(row[0].replace("D", "E").replace("d", "E")) for row in rows])
    raw_mass_fractions = np.array([float(row[1].replace("D", "E").replace("d", "E")) for row in rows])
    # 归一化后的 数分数 和 质量分数
    fractions = _normalize_fractions(raw_fractions, len(numbers))
    mass_fractions = _normalize_fractions(raw_mass_fractions, len(numbers))
    # 根据数分数和原子量计算预期的质量分数，并检查与文件中提供的质量分数是否一致
    expected_mass_fractions = _normalize_fractions(fractions * weights, len(numbers))

    # TOPS 已给出两种分数，容许文本舍入误差，但不以计算值替换源质量分数。
    if not np.allclose(mass_fractions, expected_mass_fractions, rtol=1e-4, atol=1e-6):
        raise ValueError("TOPS 的数分数和质量分数不一致，请检查提供的原子量及元素顺序")

    # 添加材料组成和离子数密度字段到 OpacityTable
    opacity.set_elements(numbers, weights)
    opacity.add_field(
        "number_fraction", fractions,
        metadata={"source_name": "No. Fraction", "source_unit": "1",
                  "fraction_type": "number", "operation": "normalize"},
    )
    opacity.add_field(
        "mass_fraction", mass_fractions,
        metadata={"source_name": "Mass Fraction", "source_unit": "1",
                  "fraction_type": "mass", "operation": "normalize"},
    )
    opacity.add_field(
        "ion_number_density", density / (np.dot(fractions, weights) * ATOMIC_MASS_G),
        metadata={"derived_from": ("mass_density", "number_fraction", "atomic_weight")},
    )
    if keep_raw:
        opacity.add_raw_field("number_fraction", raw_fractions, ("element",), unit="1")
        opacity.add_raw_field("mass_fraction", raw_mass_fractions, ("element",), unit="1")

    # 读取灰不透明度表
    gray_headers = [
        i for i, line in enumerate(lines)
        if line.lower().startswith("density") and "ross opa" in line.lower() and "planck opa" in line.lower()
    ]
    if gray_headers:
        if len(gray_headers) != nt:
            raise ValueError("TOPS 灰不透明度表数量与温度点数不一致")
        gray = np.empty((nt, nr, 5))
        for it, position in enumerate(gray_headers):
            for ir in range(nr):
                if position + ir + 1 >= len(lines):
                    raise ValueError("TOPS 灰不透明度表不完整")
                row = _numbers(lines[position + ir + 1])
                if row.size != 5:
                    raise ValueError("TOPS 灰不透明度行须有密度、Rosseland、Planck、Zbar、Z2bar 五列")
                gray[it, ir] = row
        if not np.allclose(gray[:, :, 0], density[None, :], rtol=5e-5, atol=0):
            raise ValueError("TOPS 灰不透明度行的密度顺序与网格不一致")
        for column, target, source, unit in (
            (1, "gray_rosseland_opacity", "Ross opa", "cm^2/g"),
            (2, "gray_planck_opacity", "Planck opa", "cm^2/g"),
            (3, "mean_charge", "Zbar", "1"),
            (4, "mean_squared_charge", "Z2bar", "1"),
        ):
            opacity.add_field(target, gray[:, :, column], metadata={"source_name": source, "source_unit": unit})
            if keep_raw:
                opacity.add_raw_field(source, gray[:, :, column], ("temperature", "mass_density"), unit=unit)

    # 读取多群不透明度表
    pos = _find_line(lines, "Multigroup opacities") + 1
    multigroup = np.empty((nt, nr, ng, 3))
    for it in range(nt):
        for ir in range(nr):
            pos += 1  # 当前温度、密度的数据块标题。
            if pos + ng > len(lines):
                raise ValueError("TOPS 多群不透明度数据不完整")
            for ig in range(ng):
                row = _numbers(lines[pos])
                if row.size != 3:
                    raise ValueError("TOPS 多群行须有群下边界、Rosseland、Planck 三列")
                multigroup[it, ir, ig] = row
                pos += 1
    if not np.allclose(multigroup[:, :, :, 0] * 1e3, lower_edges[None, None, :], rtol=5e-5, atol=0):
        raise ValueError("TOPS 多群数据中的光子能量顺序与网格不一致")
    for column, target, source in (
        (1, "rosseland_opacity", "Rosseland"),
        (2, "planck_absorption_opacity", "Planck"),
    ):
        opacity.add_field(target, multigroup[:, :, :, column], metadata={"source_name": source, "source_unit": "cm^2/g"})
        if keep_raw:
            opacity.add_raw_field(
                source, multigroup[:, :, :, column], ("temperature", "mass_density", "energy_group"),
                unit="cm^2/g",
            )
    return opacity
