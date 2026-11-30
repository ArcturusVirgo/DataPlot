"""以温度和质量密度为坐标的状态方程参数表。"""

import numpy as np

from .dataset import Dataset


class EosTable(Dataset):
    """固定材料组成的单温 EOS 表。

    基本物理量按 (temperature, mass_density) 存储；各元素电荷态在
    最后增加 element 维度。单位采用 eV、g/cm^3、dyn/cm^2 和 erg/g。
    本类负责存储及维度、单位检查，不执行解析、换算、插值或物理量推导。
    """

    # 标准坐标轴及其默认单位
    STANDARD_AXES = {
        "temperature": "eV",
        "mass_density": "g/cm^3",
        "element": "1",
    }

    # name : (dims, unit)
    STANDARD_FIELDS = {
        # 原子序数
        "atomic_number": (("element",), "1"),
        # 原子量
        "atomic_weight": (("element",), "u"),
        # 质量分数
        "mass_fraction": (("element",), "1"),
        # 数分数
        "number_fraction": (("element",), "1"),
        # 总的离子数密度
        "ion_number_density": (("mass_density",), "cm^-3"),
        # 电子数密度
        "electron_number_density": (("temperature", "mass_density"), "cm^-3"),
        # 压强
        "material_pressure": (("temperature", "mass_density"), "dyn/cm^2"),
        "electron_pressure": (("temperature", "mass_density"), "dyn/cm^2"),
        "ion_pressure": (("temperature", "mass_density"), "dyn/cm^2"),
        # 比内能
        "specific_internal_energy": (("temperature", "mass_density"), "erg/g"),
        "specific_electron_internal_energy": (("temperature", "mass_density"), "erg/g"),
        "specific_ion_internal_energy": (("temperature", "mass_density"), "erg/g"),
        # 比热容
        "specific_heat_capacity_at_constant_volume": (
            ("temperature", "mass_density"), "erg/g/eV"
        ),
        "specific_electron_heat_capacity_at_constant_volume": (
            ("temperature", "mass_density"), "erg/g/eV"
        ),
        "specific_ion_heat_capacity_at_constant_volume": (
            ("temperature", "mass_density"), "erg/g/eV"
        ),
        # !!! 平均电离态 !!!
        "mean_charge": (("temperature", "mass_density"), "1"),
        # 各元素平均电离态
        "element_mean_charge": (("temperature", "mass_density", "element"), "1"),
    }

    def __init__(self, temperature, mass_density, *, metadata=None):
        super().__init__(metadata=metadata)
        self.add_axis("temperature", temperature)
        self.add_axis("mass_density", mass_density)

    def add_axis(self, name, values, *, unit=None, description="", metadata=None):
        """添加坐标；温度和密度须为非空、有限、严格递增的一维数组。

        温度允许为零，密度须为正。不自动排序，避免打乱物理量的索引。
        自定义轴不限制单调性，遵循 Dataset 的一维坐标约定。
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

        super().add_axis(name, values, unit=unit, description=description, metadata=metadata)

    def add_field(self, name, values, dims=None, *, unit=None,
                  description="", metadata=None):
        """添加 EOS 物理量；标准字段补充规范，自定义字段显式给出维度和单位。"""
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
        """设置材料的全局元素列表，质量分数和数分数另行添加。"""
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
    def temperature_count(self):
        return self.sizes["temperature"]

    @property
    def mass_density_count(self):
        return self.sizes["mass_density"]

    @property
    def element_count(self):
        return self.sizes.get("element")
