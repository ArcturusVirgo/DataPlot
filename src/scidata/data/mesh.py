"""与计算程序无关的单元网格描述。"""

from types import MappingProxyType

import numpy as np


class CellMesh:
    """以单元中心和完整宽度描述一至三维网格。

    每个方向都保存 cell_count 个数，代表同一批单元的不同坐标分量，
    而非独立坐标向量。可容纳规则网格和 AMR 叶子单元，不保存父子拓扑。
    数组复制后设为只读，避免网格变化导致已绑定的物理量错位。
    """

    # 坐标系统及其对应的坐标名称，按维数升序排列
    COORDINATE_SYSTEMS = {
        "cartesian": (("x",), ("x", "y"), ("x", "y", "z")),
        "cylindrical": (("r",), ("r", "z"), ("r", "theta", "z")),
        "spherical": (("r",), ("r", "theta"), ("r", "theta", "phi")),
    }
    # 坐标名称对应的默认单位，长度单位为 cm，角度单位为 rad
    COORDINATE_UNITS = {
        "x": "cm", "y": "cm", "z": "cm", "r": "cm",
        "theta": "rad", "phi": "rad",
    }

    def __init__(self, centers, widths, *, geometry="cartesian",
                 level=None, block_id=None, metadata=None):
        if geometry not in self.COORDINATE_SYSTEMS:
            raise ValueError(f"不支持的坐标系 {geometry!r}")

        # 查找符合几何约定的坐标名称，确保中心与宽度的坐标名一致
        names = next((
            names for names in self.COORDINATE_SYSTEMS[geometry]
            if set(names) == set(centers)
        ), ())
        if not names or set(widths) != set(names):
            raise ValueError(f"{geometry}: 中心与宽度的坐标名必须一致且符合坐标系约定")

        # 检查中心与宽度的有效性，确保所有方向的单元数量一致
        center_data, width_data = {}, {}
        cell_count = None
        for name in names:
            center = np.array(centers[name], dtype=float, copy=True)
            width = np.array(widths[name], dtype=float, copy=True)
            if (
                center.ndim != 1 or center.size == 0 or width.shape != center.shape
                or not np.all(np.isfinite(center)) or not np.all(np.isfinite(width))
                or np.any(width <= 0)
            ):
                raise ValueError(f"{name}: 中心与宽度必须是等长有限一维数组，宽度须为正")
            if cell_count is not None and center.size != cell_count:
                raise ValueError("所有方向的单元数量必须一致")
            cell_count = center.size
            center.setflags(write=False)
            width.setflags(write=False)
            center_data[name], width_data[name] = center, width

        self._geometry = geometry
        self._coordinate_names = names
        self._centers = MappingProxyType(center_data)
        self._widths = MappingProxyType(width_data)
        self._cell_count = cell_count
        self._level = self._cell_labels(level, "level")
        self._block_id = self._cell_labels(block_id, "block_id")
        self.metadata = {} if metadata is None else dict(metadata)

    def _cell_labels(self, values, name):
        if values is None:
            return None
        labels = np.array(values, copy=True)
        if (
            labels.shape != (self.cell_count,)
            or not np.issubdtype(labels.dtype, np.integer)
            or np.any(labels < 0)
        ):
            raise ValueError(f"{name} 必须为长度等于单元数的非负整数数组")
        labels.setflags(write=False)
        return labels

    @property
    def geometry(self):
        return self._geometry

    @property
    def coordinate_names(self):
        return self._coordinate_names

    @property
    def ndim(self):
        return len(self.coordinate_names)

    @property
    def cell_count(self):
        return self._cell_count

    @property
    def centers(self):
        return self._centers

    @property
    def widths(self):
        return self._widths

    @property
    def units(self):
        return {name: self.COORDINATE_UNITS[name] for name in self.coordinate_names}

    @property
    def level(self):
        return self._level

    @property
    def block_id(self):
        return self._block_id

    @property
    def lower_bounds(self):
        return {name: self.centers[name] - self.widths[name] / 2 for name in self.coordinate_names}

    @property
    def upper_bounds(self):
        return {name: self.centers[name] + self.widths[name] / 2 for name in self.coordinate_names}
