"""读取层共用的材料组成处理和换算常量。"""

import numpy as np


ATOMIC_MASS_G = 1.66053906660e-24
K_TO_EV = 1.380649e-23 / 1.602176634e-19
J_TO_ERG = 1e7


def _elements(atomic_numbers, atomic_weights):
    # 检查原子序数和原子量的有效性，并返回 numpy 数组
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


def _normalize_fractions(values, element_count):
    # 检查组分数的有效性，并返回归一化的 numpy 数组
    fractions = np.asarray(values, dtype=float)
    if (
        fractions.shape != (element_count,) or not np.all(np.isfinite(fractions))
        or np.any(fractions < 0) or not np.isfinite(fractions.sum())
        or fractions.sum() <= 0
    ):
        raise ValueError("材料组分分数须与元素数一致，非负且总和为正")
    return fractions / fractions.sum()


def _add_composition(table, numbers, weights, fractions, *, fraction_type, source_name):
    """添加固定材料组成，显式指定源分数类型并计算另一种分数。

    fraction_type="number" 时由数分数计算质量分数；"mass" 时反向计算。
    输入分数先归一化。仅用于全局一维组成，空间变化的组分由读取器按单元处理。
    """
    if fraction_type not in ("number", "mass"):
        raise ValueError("fraction_type 必须是 'number' 或 'mass'")
    # 获取经检查后的原子序数、原子量和归一化分数
    numbers, weights = _elements(numbers, weights)
    fractions = _normalize_fractions(fractions, len(numbers))

    # 根据输入的组分计算另一种组分
    if fraction_type == "number":
        source_field, derived_field = "number_fraction", "mass_fraction"
        derived = fractions * weights
        operation = "number_to_mass"
    else:
        source_field, derived_field = "mass_fraction", "number_fraction"
        derived = fractions / weights
        operation = "mass_to_number"
    derived = _normalize_fractions(derived, len(numbers))

    # 添加元素和组分字段到表中
    table.set_elements(numbers, weights)
    table.add_field(
        source_field, fractions,
        metadata={"source_name": source_name, "source_unit": "1",
                  "fraction_type": fraction_type, "operation": "normalize"},
    )
    table.add_field(
        derived_field, derived,
        metadata={"derived_from": (source_field, "atomic_weight"), "operation": operation},
    )
