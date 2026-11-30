"""读取层共用的材料组成处理和换算常量。"""

import numpy as np


ATOMIC_MASS_G = 1.66053906660e-24
K_TO_EV = 1.380649e-23 / 1.602176634e-19
J_TO_ERG = 1e7


def _elements(atomic_numbers, atomic_weights):
    numbers = np.asarray(atomic_numbers, dtype=float)
    weights = np.asarray(atomic_weights, dtype=float)
    if (
        numbers.ndim != 1 or numbers.size == 0 or weights.shape != numbers.shape
        or not np.all(np.isfinite(numbers)) or not np.all(np.isfinite(weights))
        or np.any(numbers <= 0) or np.any(numbers != np.floor(numbers))
        or np.any(weights <= 0)
    ):
        raise ValueError("原子序数须为正整数、原子量须为正数，两者为等长一维数组")
    return numbers.astype(int), weights


def _number_fractions(values, element_count):
    fractions = np.asarray(values, dtype=float)
    if (
        fractions.shape != (element_count,) or not np.all(np.isfinite(fractions))
        or np.any(fractions < 0) or not np.isfinite(fractions.sum())
        or fractions.sum() <= 0
    ):
        raise ValueError("材料数分数须与元素数一致，非负且总和为正")
    return fractions / fractions.sum()


def _add_composition(table, numbers, weights, fractions, *, source_name):
    """添加固定材料组成，同时由数分数和原子量计算质量分数。"""
    table.set_elements(numbers, weights)
    table.add_field(
        "number_fraction", fractions,
        metadata={"source_name": source_name, "source_unit": "1", "operation": "normalize"},
    )
    mass_fractions = fractions * weights
    mass_fractions /= mass_fractions.sum()
    table.add_field(
        "mass_fraction", mass_fractions,
        metadata={"derived_from": ("number_fraction", "atomic_weight")},
    )
