import numpy as np

from .field import DataField


class GridData:
    """通用多维科学数据容器"""

    def __init__(self):
        self.meta_data = {}

        self.axes: dict[str, DataField] = {}
        self.variables: dict[str, DataField] = {}

    def add_axis(self, name, values, unit="", description="", attrs=None):
        """添加坐标轴"""

        if name in self.axes or name in self.variables:
            raise ValueError(f"{name} 已存在")

        values = np.asarray(values)

        if values.ndim != 1:
            raise ValueError("坐标轴必须为一维数组")

        self.axes[name] = DataField(
            values=values.copy(),
            dims=(name,),
            unit=unit,
            description=description,
            attrs={} if attrs is None else dict(attrs)
        )

    def add_variable(self, name, values, dims, unit="", description="", attrs=None):
        """添加因变量"""

        if name in self.variables or name in self.axes:
            raise ValueError(f"{name} 已存在")

        values = np.asarray(values)
        dims = tuple(dims)

        if len(set(dims)) != len(dims):
            raise ValueError("维度名称不能重复")

        for dim in dims:
            if dim not in self.axes:
                raise ValueError(f"坐标轴 {dim} 不存在")

        expected_shape = tuple(
            len(self.axes[dim].values) for dim in dims
        )

        if values.shape != expected_shape:
            raise ValueError(
                f"{name}: 期望 {expected_shape}, "
                f"实际 {values.shape}"
            )

        self.variables[name] = DataField(
            values=values.copy(),
            dims=dims,
            unit=unit,
            description=description,
            attrs={} if attrs is None else dict(attrs)
        )

    def __getitem__(self, name):
        """获取坐标轴或因变量的 NumPy 数组"""

        if name in self.axes:
            return self.axes[name].values

        return self.variables[name].values

    def get_field(self, name):
        """获取完整 DataField 对象"""

        if name in self.axes:
            return self.axes[name]

        return self.variables[name]

    @property
    def sizes(self):
        """所有坐标轴的长度"""
        return {
            name: len(axis.values)
            for name, axis in self.axes.items()
        }
