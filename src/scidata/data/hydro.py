"""单个时刻的流体空间场数据。"""

import numpy as np

from .dataset import Dataset
from .mesh import CellMesh


class HydroSnapshot(Dataset):
    """流体快照；空间网格、物理量和源字段分别管理。

    单元量维度为 (cell,)，元素组分为 (cell, element)。标准单位采用
    cm、g、s 和 eV。这里只检查单位和维度，不执行换算、插值或物理量推导。
    """

    STANDARD_FIELDS = {
        # 原子序数 原子量
        "atomic_number": (("element",), "1"),
        "atomic_weight": (("element",), "u"),
        # 组分分数
        "mass_fraction": (("cell", "element"), "1"),
        "number_fraction": (("cell", "element"), "1"),
        # 各元素平均电荷态
        "element_mean_charge": (("cell", "element"), "1"),
        # 质量密度
        "mass_density": (("cell",), "g/cm^3"),
        # 温度
        "temperature": (("cell",), "eV"),
        # 电子温度
        "electron_temperature": (("cell",), "eV"),
        # 离子温度
        "ion_temperature": (("cell",), "eV"),
        # 辐射场温度
        "radiation_temperature": (("cell",), "eV"),
        # 速度
        "velocity_x": (("cell",), "cm/s"),
        "velocity_y": (("cell",), "cm/s"),
        "velocity_z": (("cell",), "cm/s"),
        "velocity_r": (("cell",), "cm/s"),
        "velocity_theta": (("cell",), "cm/s"),
        "velocity_phi": (("cell",), "cm/s"),
        # 压强
        "material_pressure": (("cell",), "dyn/cm^2"),
        "electron_pressure": (("cell",), "dyn/cm^2"),
        "ion_pressure": (("cell",), "dyn/cm^2"),
        "radiation_pressure": (("cell",), "dyn/cm^2"),
        # 能量密度
        "specific_internal_energy": (("cell",), "erg/g"),
        "specific_total_energy": (("cell",), "erg/g"),
        "specific_ion_internal_energy": (("cell",), "erg/g"),
        "specific_electron_internal_energy": (("cell",), "erg/g"),
        "specific_radiation_energy": (("cell",), "erg/g"),
        # 平均电荷态
        "mean_charge": (("cell",), "1"),
    }

    def __init__(self, mesh, *, time=None, metadata=None):
        if not isinstance(mesh, CellMesh):
            raise TypeError("mesh 必须是 CellMesh 对象")
        super().__init__(metadata=metadata)
        self._mesh = mesh
        self.add_axis("cell", np.arange(mesh.cell_count), unit="1")
        self.time = time

    def add_field(self, name, values, dims=None, *, unit=None,
                  description="", metadata=None):
        """添加物理量。标准字段补充维度和单位，自定义字段必须显式给出。"""
        if name in ("atomic_number", "atomic_weight"):
            raise ValueError(f"{name} 请通过 set_elements() 设置")
        if name == "time":
            raise ValueError("快照时间请通过 time 属性设置，单位为 s")
        if name in CellMesh.COORDINATE_UNITS or name in ("level", "block_id"):
            raise ValueError(f"{name} 属于网格信息，请通过 CellMesh 保存")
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
        """设置全局元素列表；组分分数通过 add_field 单独保存。"""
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
    def mesh(self):
        return self._mesh

    @property
    def time(self):
        return self.metadata["time"]

    @time.setter
    def time(self, value):
        if value is not None:
            value = np.asarray(value, dtype=float)
            if value.ndim != 0 or not np.isfinite(value):
                raise ValueError("快照时间必须是有限标量或 None")
            value = float(value)
        self.metadata["time"] = value
        self.metadata["time_unit"] = "s"

    @property
    def geometry(self):
        return self.mesh.geometry

    @property
    def coordinate_names(self):
        return self.mesh.coordinate_names

    @property
    def ndim(self):
        return self.mesh.ndim

    @property
    def cell_count(self):
        return self.mesh.cell_count

    @property
    def element_count(self):
        return self.sizes.get("element")
