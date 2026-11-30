"""按源文件格式读取科学数据的公开接口。"""

from .cn4 import read_cn4_eos, read_cn4_opacity
from .flash import read_flash_hydro
from .tops import read_tops_opacity

__all__ = [
    "read_cn4_eos", "read_cn4_opacity", "read_tops_opacity", "read_flash_hydro",
]
