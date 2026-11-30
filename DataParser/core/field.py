import numpy as np
from dataclasses import dataclass, field
from typing import Any


@dataclass
class DataField:
    values: np.ndarray
    dims: tuple[str, ...]
    unit: str = ""
    description: str = ""
    attrs: dict[str, Any] = field(default_factory=dict)
