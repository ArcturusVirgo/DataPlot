
import numpy as np
import periodictable as pt
from scipy import constants as const


# =========================================================
# 长度转换
# =========================================================

def m_to_cm(val):
    return val * 1e2


def cm_to_m(val):
    return val * 1e-2


def nm_to_m(val):
    return val * 1e-9


def m_to_nm(val):
    return val * 1e9


# =========================================================
# 逆长度、面积密度、体积数密度转换
# =========================================================

def inv_cm_to_inv_m(val):
    return val * 1e2


def inv_m_to_inv_cm(val):
    return val * 1e-2


def inv_cm2_to_inv_m2(val):
    return val * 1e4


def inv_m2_to_inv_cm2(val):
    return val * 1e-4


def inv_cm3_to_inv_m3(val):
    return val * 1e6


def inv_m3_to_inv_cm3(val):
    return val * 1e-6


# =========================================================
# 波长、光子能量、频率转换
# =========================================================

def nm_to_eV(lambda_):
    return const.h * const.c / (lambda_ * 1e-9) / const.e


def eV_to_nm(energy):
    return const.h * const.c / (energy * const.e) * 1e9


def nm_to_Hz(val):
    return const.c / nm_to_m(val)


def m_to_Hz(val):
    return const.c / val


def K_to_eV(val):
    return val * const.k / const.e


def eV_to_K(val):
    return val * const.e / const.k


# =========================================================
# 温度转换
# =========================================================

def eV_to_K(val):
    return val * const.e / const.k


def K_to_eV(val):
    return val * const.k / const.e


# =========================================================
# 角度转换
# =========================================================

def rad_to_deg(val):
    return val / np.pi * 180.0


def deg_to_rad(val):
    return val / 180.0 * np.pi


# =========================================================
# 质量密度与原子数密度转换
# =========================================================

def get_atomic_weight(elem_z):
    return pt.elements[int(elem_z)].mass


def g_inv_cm3_to_inv_cm3(val, elem_z):
    atomic_weight = get_atomic_weight(elem_z)
    return val / atomic_weight * const.N_A


def g_inv_cm3_to_inv_m3(val, elem_z):
    return inv_cm3_to_inv_m3(
        g_inv_cm3_to_inv_cm3(val, elem_z)
    )


def inv_cm3_to_g_inv_cm3(val, elem_z):
    atomic_weight = get_atomic_weight(elem_z)
    return val / const.N_A * atomic_weight


def inv_m3_to_g_inv_cm3(val, elem_z):
    return inv_cm3_to_g_inv_cm3(
        inv_m3_to_inv_cm3(val), elem_z
    )
