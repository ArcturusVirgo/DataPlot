"""数据对象共用的坐标、字段和元信息管理。"""

import numpy as np

from .field import Field


class Dataset:
    """按名称保存坐标轴、标准/自定义字段及独立的源字段命名空间。

    axes 中的轴定义各维度长度。raw_fields 与 fields 共用这些维度，
    可以保留相同的字段名，但不参与 __getitem__ 的标准字段查询。
    """

    def __init__(self, *, metadata=None):
        self.metadata = {} if metadata is None else dict(metadata)
        self.axes: dict[str, Field] = {}
        self.fields: dict[str, Field] = {}
        self.raw_fields: dict[str, Field] = {}

    def _check_name(self, name, *, raw=False):
        if not isinstance(name, str) or not name.strip():
            raise ValueError("字段名必须是非空字符串")
        if raw:
            exists = name in self.raw_fields
        else:
            exists = name in self.axes or name in self.fields
        if exists:
            raise ValueError(f"字段 {name!r} 已存在")

    def _check_shape(self, name, field):
        for dim in field.dims:
            if dim not in self.axes:
                raise ValueError(f"{name}: 维度 {dim!r} 尚未定义")
        expected = tuple(len(self.axes[dim].values) for dim in field.dims)
        if field.values.shape != expected:
            raise ValueError(f"{name}: 期望形状 {expected}，实际为 {field.values.shape}")

    def add_axis(self, name, values, *, unit="", description="", metadata=None):
        """添加定义维度长度的一维坐标轴。"""
        self._check_name(name)
        if np.ndim(values) != 1:
            raise ValueError("坐标轴必须是一维数组")
        self.axes[name] = Field(
            values, (name,), unit, description,
            {} if metadata is None else metadata,
        )

    def add_field(self, name, values, dims, *, unit="", description="", metadata=None):
        """添加与坐标轴形状一致的字段。"""
        self._check_name(name)
        data = Field(values, dims, unit, description, {} if metadata is None else metadata)
        self._check_shape(name, data)
        self.fields[name] = data

    def add_raw_field(self, name, values, dims, *, unit="", description="", metadata=None):
        """保留源字段原名和原单位；数据应已排列到本对象的维度上。"""
        self._check_name(name, raw=True)
        data = Field(values, dims, unit, description, {} if metadata is None else metadata)
        self._check_shape(name, data)
        self.raw_fields[name] = data

    def list_fields(self, *, dims=None):
        """按添加顺序返回标准/自定义字段名称，不包含坐标轴及 raw_fields。

        dims 为 None 时返回全部字段；指定时按维度及其顺序精确匹配。
        例如 dims=("cell",) 筛选单元标量场，也可简写为 dims="cell"。
        此方法仅筛选维度，不检查具体处理函数对数值类型等条件的要求。
        """
        if dims is None:
            return list(self.fields)
        dims = (dims,) if isinstance(dims, str) else tuple(dims)
        return [name for name, field in self.fields.items() if field.dims == dims]

    def get_field(self, name):
        """获取标准/自定义字段或坐标轴的完整 Field。"""
        if name in self.axes:
            return self.axes[name]
        return self.fields[name]

    def __getitem__(self, name):
        return self.get_field(name).values

    def __contains__(self, name):
        return name in self.axes or name in self.fields

    @property
    def sizes(self):
        return {name: len(axis.values) for name, axis in self.axes.items()}
