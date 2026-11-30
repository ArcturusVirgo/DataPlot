"""以温度、质量密度和光子能群组织的不透明度参数表。"""

import numpy as np

from .dataset import Dataset


class OpacityTable(Dataset):
    """固定材料组成的多群不透明度表。

    多群字段维度为 (temperature, mass_density, energy_group)，灰字段为
    (temperature, mass_density)。温度及光子能量使用 eV，不透明度使用
    cm^2/g。这里只存储数据并检查维度、单位，不执行换算、插值或能群合并。
    """

    # 默认坐标轴
    STANDARD_AXES = {
        "temperature": "eV",
        "mass_density": "g/cm^3",
        "element": "1",
        "energy_group": "1",
        "photon_energy_edge": "eV",
    }

    STANDARD_FIELDS = {
        # 原子序数、原子量
        "atomic_number": (("element",), "1"),
        "atomic_weight": (("element",), "u"),
        # 质量分数
        "mass_fraction": (("element",), "1"),
        # 数分数
        "number_fraction": (("element",), "1"),
        # 离子数密度
        "ion_number_density": (("mass_density",), "cm^-3"),
        # 平均电荷态
        "mean_charge": (("temperature", "mass_density"), "1"),
        "mean_squared_charge": (("temperature", "mass_density"), "1"),
        # 各元素的平均电荷态
        "element_mean_charge": (("temperature", "mass_density", "element"), "1"),
        # 不透明度
        "rosseland_opacity": (
            ("temperature", "mass_density", "energy_group"), "cm^2/g"
        ),
        "planck_absorption_opacity": (
            ("temperature", "mass_density", "energy_group"), "cm^2/g"
        ),
        "planck_emission_opacity": (
            ("temperature", "mass_density", "energy_group"), "cm^2/g"
        ),
        # 灰不透明度
        "gray_rosseland_opacity": (("temperature", "mass_density"), "cm^2/g"),
        "gray_planck_opacity": (("temperature", "mass_density"), "cm^2/g"),
    }

    def __init__(self, temperature, mass_density, photon_energy_edges, *, metadata=None):
        super().__init__(metadata=metadata)
        self.add_axis("temperature", temperature)
        self.add_axis("mass_density", mass_density)
        self.add_axis("photon_energy_edge", photon_energy_edges)
        self.add_axis("energy_group", np.arange(len(self["photon_energy_edge"]) - 1))

    def add_axis(self, name, values, *, unit=None, description="", metadata=None):
        """添加参数轴，不自动排序、补充边界或转换单位。

        温度、密度使用与 EosTable 一致的约定。能群边界须非负、严格递增，
        至少包含两个值；仅最后一个边界允许显式为正无穷。
        """
        if name in self.STANDARD_AXES:
            standard_unit = self.STANDARD_AXES[name]
            unit = standard_unit if unit is None else unit
            if unit != standard_unit:
                raise ValueError(f"{name} 的单位应为 {standard_unit}")
        elif unit is None:
            unit = ""

        if name in ("temperature", "mass_density"):
            values = np.asarray(values, dtype=float)
            if (
                values.ndim != 1 or values.size == 0
                or not np.all(np.isfinite(values))
                or np.any(np.diff(values) <= 0)
            ):
                raise ValueError(f"{name} 必须是非空、有限、严格递增的一维数组")
            if name == "temperature" and np.any(values < 0):
                raise ValueError("温度不能为负数")
            if name == "mass_density" and np.any(values <= 0):
                raise ValueError("质量密度必须为正数")

        if name == "photon_energy_edge":
            values = np.asarray(values, dtype=float)
            if (
                values.ndim != 1 or values.size < 2
                or not np.all(np.isfinite(values[:-1]))
                or not (np.isfinite(values[-1]) or np.isposinf(values[-1]))
                or np.any(values < 0) or np.any(np.diff(values) <= 0)
            ):
                raise ValueError("能群边界须为至少两个非负递增值，仅最后一个允许为正无穷")

        super().add_axis(name, values, unit=unit, description=description, metadata=metadata)

    def add_field(self, name, values, dims=None, *, unit=None,
                  description="", metadata=None):
        """添加不透明度或材料信息，标准字段自动补充维度和单位。"""
        if name in self.STANDARD_AXES:
            raise ValueError(f"{name} 是坐标轴，请通过 add_axis() 设置")
        if name in ("atomic_number", "atomic_weight"):
            raise ValueError(f"{name} 请通过 set_elements() 设置")
        if name in self.STANDARD_FIELDS:
            standard_dims, standard_unit = self.STANDARD_FIELDS[name]
            dims = standard_dims if dims is None else dims
            dims = (dims,) if isinstance(dims, str) else tuple(dims)
            unit = standard_unit if unit is None else unit
            if dims != standard_dims or unit != standard_unit:
                raise ValueError(f"{name} 的维度应为 {standard_dims}，单位应为 {standard_unit}")
        elif dims is None or unit is None:
            raise ValueError("自定义字段必须显式给出 dims 和 unit")
        
        super().add_field(name, values, dims, unit=unit, description=description, metadata=metadata)

    def set_elements(self, atomic_numbers, atomic_weights):
        """设置全局元素列表；材料组分另存 mass_fraction/number_fraction。"""
        if "element" in self or "atomic_number" in self or "atomic_weight" in self:
            raise ValueError("元素信息已经存在")
        numbers = np.asarray(atomic_numbers, dtype=float)
        weights = np.asarray(atomic_weights, dtype=float)
        if (
            numbers.ndim != 1 or numbers.size == 0 or weights.shape != numbers.shape
            or not np.all(np.isfinite(numbers)) or not np.all(np.isfinite(weights))
            or np.any(numbers <= 0) or np.any(numbers != np.floor(numbers))
            or np.any(weights <= 0)
        ):
            raise ValueError("原子序数必须为正整数、原子量必须为正数，两者为等长一维数组")
        self.add_axis("element", np.arange(numbers.size), unit="1")
        super().add_field("atomic_number", numbers.astype(int), ("element",), unit="1")
        super().add_field("atomic_weight", weights, ("element",), unit="u")

    @property
    def photon_energy_edges(self):
        return self["photon_energy_edge"]

    @property
    def energy_group_count(self):
        return self.sizes["energy_group"]

    @property
    def temperature_count(self):
        return self.sizes["temperature"]

    @property
    def mass_density_count(self):
        return self.sizes["mass_density"]

    @property
    def element_count(self):
        return self.sizes.get("element")
