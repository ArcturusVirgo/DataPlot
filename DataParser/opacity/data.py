
import numpy as np

from ..core.grid_data import GridData

class OpacityDataStructure(GridData):
    """多群不透明度数据结构"""

    STANDARD_AXES = {
        "elem": "index",
        "t": "eV",
        "rho": "g/cm^3",
        "group": "index",
        "group_edge": "eV",
    }

    STANDARD_VARIABLES = {
        # 材料信息
        "atomic_number": (("elem",), "1"),
        "atomic_weight": (("elem",), "u"),
        "atom_fraction": (("elem",), "1"),

        # 原始离子数密度
        "nion": (("rho",), "cm^-3"),

        # 多群不透明度
        "kappa_rosseland": (
            ("t", "rho", "group"), "cm^2/g"
        ),
        "kappa_planck_abs": (
            ("t", "rho", "group"), "cm^2/g"
        ),
        "kappa_planck_emiss": (
            ("t", "rho", "group"), "cm^2/g"
        ),
    }

    def __init__(self, origin_filepath=None):
        super().__init__()
        self.meta_data["filepath"] = origin_filepath

    def add_axis(self, name, values, unit=None,
                 description="", attrs=None):
        """添加坐标轴"""

        if name in self.STANDARD_AXES:
            standard_unit = self.STANDARD_AXES[name]

            if unit is None:
                unit = standard_unit
            elif unit != standard_unit:
                raise ValueError(
                    f"{name} 的单位应为 {standard_unit}"
                )

        elif unit is None:
            unit = ""

        super().add_axis(
            name, values, unit, description, attrs
        )

    def add_variable(self, name, values, dims=None,
                     unit=None, description="", attrs=None):
        """添加不透明度变量"""

        if name in self.STANDARD_VARIABLES:
            standard_dims, standard_unit = (
                self.STANDARD_VARIABLES[name]
            )

            if dims is None:
                dims = standard_dims
            if unit is None:
                unit = standard_unit

            if tuple(dims) != standard_dims or unit != standard_unit:
                raise ValueError(
                    f"{name} 不符合标准维度或单位"
                )

        super().add_variable(
            name=name,
            values=values,
            dims=dims,
            unit="" if unit is None else unit,
            description=description,
            attrs=attrs
        )

    def set_temperature(self, temperature):
        """设置温度网格，单位 eV"""
        self.add_axis("t", temperature)

    def set_density(self, density):
        """设置质量密度网格，单位 g/cm^3"""
        self.add_axis("rho", density)

    def set_element(self, atomic_numbers, atomic_weights):
        """设置材料组成"""

        self.add_axis(
            "elem", np.arange(len(atomic_numbers))
        )

        self.add_variable(
            "atomic_number", atomic_numbers
        )

        self.add_variable(
            "atomic_weight", atomic_weights
        )

    def set_groups(self, group_bounds):
        """设置辐射群边界，单位 eV"""

        group_bounds = np.asarray(group_bounds)

        self.add_axis(
            "group", np.arange(len(group_bounds) - 1)
        )

        self.add_axis(
            "group_edge", group_bounds
        )

    @property
    def t_num(self):
        return self.sizes.get("t")

    @property
    def rho_num(self):
        return self.sizes.get("rho")

    @property
    def elem_num(self):
        return self.sizes.get("elem")

    @property
    def group_num(self):
        return self.sizes.get("group")

    @property
    def group_bounds(self):
        return self["group_edge"]
