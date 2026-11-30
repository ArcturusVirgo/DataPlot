"""带有维度、单位和元信息的数组。"""

from dataclasses import dataclass, field
from typing import Any

import numpy as np


@dataclass
class Field:
    """独立保存输入数组；单位为空表示未知，'1' 表示无量纲。

    字段仅记录单位，不执行换算。metadata 可记录 source_name、source_unit
    或推导过程等信息。
    """

    values: np.ndarray
    dims: tuple[str, ...]
    unit: str = ""
    description: str = ""
    metadata: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        self.values = np.array(self.values, copy=True)
        self.dims = (self.dims,) if isinstance(self.dims, str) else tuple(self.dims)
        self.metadata = dict(self.metadata)
        if any(not isinstance(dim, str) or not dim.strip() for dim in self.dims):
            raise ValueError("维度名称必须是非空字符串")
        if len(set(self.dims)) != len(self.dims):
            raise ValueError("维度名称不能重复")
        if self.values.ndim != len(self.dims):
            raise ValueError(f"数组维数 {self.values.ndim} 与 dims={self.dims} 不一致")
        if not isinstance(self.unit, str):
            raise TypeError("unit 必须是字符串")
