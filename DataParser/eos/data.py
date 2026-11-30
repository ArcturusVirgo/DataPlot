import numpy as np

from ..core.grid_data import GridData


class EOSDataStructure(GridData):
    """EOS 专用数据结构"""

    STANDARD_AXES = {
        "elem": "index",
        "t": "eV",
        "rho": "g/cm^3",
    }

    STANDARD_VARIABLES = {
        # 材料
        "atomic_number": (("elem",), "1"),
        "atomic_weight": (("elem",), "u"),
        "mass_fraction": (("elem",), "1"),
        "number_fraction": (("elem",), "1"),

        # 压强
        "pion": (("t", "rho"), "dyn/cm^2"),
        "pele": (("t", "rho"), "dyn/cm^2"),

        # 比内能
        "eion": (("t", "rho"), "erg/g"),
        "eele": (("t", "rho"), "erg/g"),

        # 电离
        "elem_ave_charge": (("t", "rho", "elem"), "1"),
    }

    def __init__(self, origin_filepath=None):
        super().__init__()

        self.meta_data["filepath"] = origin_filepath

    @property
    def ready_flag(self):
        """温度、密度、元素信息的初始化状态"""

        return [
            "t" in self.axes,
            "rho" in self.axes,
            (
                "elem" in self.axes
                and "atomic_number" in self.variables
                and "atomic_weight" in self.variables
            )
        ]

    @property
    def is_ready(self):
        """是否完成基础信息初始化"""
        return all(self.ready_flag)

    def add_axis(self, name, values, unit=None,
                 description="", attrs=None):
        """添加坐标轴，并检查标准单位"""

        standard_unit = self.STANDARD_AXES.get(name)

        if standard_unit is not None:
            if unit is None:
                unit = standard_unit
            elif unit != standard_unit:
                raise ValueError(
                    f"{name} 的标准单位为 {standard_unit}"
                )
        elif unit is None:
            unit = ""

        super().add_axis(
            name=name,
            values=values,
            unit=unit,
            description=description,
            attrs=attrs
        )

    def set_temperature(self, temperature):
        """设置温度坐标，单位 eV"""

        self.add_axis(
            name="t",
            values=temperature,
            description="Temperature"
        )

    def set_density(self, density):
        """设置质量密度坐标，单位 g/cm^3"""

        self.add_axis(
            name="rho",
            values=density,
            description="Mass density"
        )

    def set_element(self, atomic_numbers, atomic_weights):
        """设置元素组成"""

        if "elem" in self.axes:
            raise ValueError("元素信息已经初始化")

        atomic_numbers = np.asarray(atomic_numbers)
        atomic_weights = np.asarray(atomic_weights)

        if (
            atomic_numbers.ndim != 1
            or atomic_numbers.size == 0
            or atomic_numbers.shape != atomic_weights.shape
        ):
            raise ValueError("元素信息数组形状不正确")

        # 创建元素坐标
        self.add_axis(
            name="elem",
            values=np.arange(len(atomic_numbers)),
            description="Element index"
        )

        # 设置材料变量
        for name, values, description in [
            ("atomic_number", atomic_numbers, "Atomic number"),
            ("atomic_weight", atomic_weights, "Atomic weight")
        ]:
            dims, unit = self.STANDARD_VARIABLES[name]

            super().add_variable(
                name=name,
                values=values,
                dims=dims,
                unit=unit,
                description=description
            )

    def add_variable(self, name, values, dims=None,
                     unit=None, description="", attrs=None):
        """添加 EOS 物理变量"""

        # 材料信息统一通过 set_element 初始化
        if name in ("atomic_number", "atomic_weight"):
            raise ValueError(
                f"{name} 应通过 set_element() 设置"
            )

        if not self.is_ready:
            raise RuntimeError(
                "请先设置温度、密度和元素信息"
            )

        # 读取标准变量规范
        if name in self.STANDARD_VARIABLES:
            standard_dims, standard_unit = (
                self.STANDARD_VARIABLES[name]
            )

            if dims is None:
                dims = standard_dims
            if unit is None:
                unit = standard_unit

            if tuple(dims) != standard_dims:
                raise ValueError(
                    f"{name} 的维度应为 {standard_dims}"
                )

            if unit != standard_unit:
                raise ValueError(
                    f"{name} 的单位应为 {standard_unit}"
                )

        else:
            # 自定义变量必须提供维度和单位
            if dims is None or unit is None:
                raise ValueError(
                    "自定义变量必须指定 dims 和 unit"
                )

        super().add_variable(
            name=name,
            values=values,
            dims=dims,
            unit=unit,
            description=description,
            attrs=attrs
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
    def t_list(self):
        return self["t"] if "t" in self.axes else None

    @property
    def rho_list(self):
        return self["rho"] if "rho" in self.axes else None
