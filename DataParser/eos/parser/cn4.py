
import numpy as np


from ..data import EOSDataStructure
from ...core.unit_converter import inv_cm3_to_g_inv_cm3

def read_cn4_eos(filepath, atomic_numbers, atomic_weights):
    """读取 CN4 文件，返回 EOSDataStructure"""

    atomic_numbers = np.asarray(atomic_numbers)
    atomic_weights = np.asarray(atomic_weights)

    def read_values(f, n):
        """读取 Fortran (4E12.6) 格式"""
        values = []

        for _ in range((n + 3) // 4):
            line = f.readline().rstrip("\r\n")

            for i in range(0, len(line), 12):
                field = line[i:i + 12].strip()
                if field:
                    values.append(float(field.replace("D", "E")))

        return np.asarray(values[:n], dtype=np.float64)

    with open(filepath, "r") as f:

        # 网格数量
        line = f.readline()
        nt = int(line[:10])
        nr = int(line[10:20])

        # 忽略文件中的原子序数
        f.readline()

        # 元素数分数
        fracsp = np.array([
            float(x.replace("D", "E"))
            for x in f.readline()[21:].split()
        ])
        fracsp = fracsp / fracsp.sum()

        # 辐射群数
        ngroups = int(f.readline().split()[0])

        # 温度和离子数密度
        t = read_values(f, nt)
        nion = read_values(f, nr)

        # EOS 矩阵，温度索引变化最快
        names = (
            "zbar", "dzdt",
            "pion", "pele",
            "dpidt", "dpedt",
            "eion", "eele",
            "cvion", "cvele",
            "deidn", "deedn"
        )

        tables = {
            name: read_values(f, nt * nr).reshape(nr, nt).T
            for name in names
        }

    # 离子数密度转换为质量密度 (g/cm^3)
    amu = 1.66053906660e-24
    rho = nion * np.dot(fracsp, atomic_weights) * amu

    # 创建 EOS 数据结构
    eos = EOSDataStructure(filepath)

    eos.meta_data.update({
        "format": "CN4",
        "ngroups": ngroups
    })

    eos.set_temperature(t)
    eos.set_density(rho)
    eos.set_element(atomic_numbers, atomic_weights)

    # 材料组成和原始离子数密度
    eos.add_variable(
        "atom_fraction", fracsp,
        dims=("elem",), unit="1"
    )

    eos.add_variable(
        "nion", nion,
        dims=("rho",), unit="cm^-3"
    )

    # 平均电荷态
    eos.add_variable(
        "ave_charge_tot", tables["zbar"],
        dims=("t", "rho"), unit="1"
    )

    if len(atomic_numbers) == 1:
        eos.add_variable(
            "elem_ave_charge",
            tables["zbar"][:, :, None]
        )

    # 单位转换系数与单位
    specs = {
        "dzdt":  (1.0, "1/eV"),
        "pion":  (1e7, "dyn/cm^2"),
        "pele":  (1e7, "dyn/cm^2"),
        "dpidt": (1e7, "dyn/cm^2/eV"),
        "dpedt": (1e7, "dyn/cm^2/eV"),
        "eion":  (1e7, "erg/g"),
        "eele":  (1e7, "erg/g"),
        "cvion": (1e7, "erg/g/eV"),
        "cvele": (1e7, "erg/g/eV"),
        "deidn": (1e7, "erg*cm^3/g"),
        "deedn": (1e7, "erg*cm^3/g")
    }

    for name, (factor, unit) in specs.items():
        values = tables[name] * factor

        if name in eos.STANDARD_VARIABLES:
            eos.add_variable(name, values)
        else:
            eos.add_variable(
                name, values,
                dims=("t", "rho"),
                unit=unit
            )

    return eos
