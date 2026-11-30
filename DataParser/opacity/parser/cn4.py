
import numpy as np

from ..data import OpacityDataStructure

def read_cn4_opacity(filepath, atomic_numbers, atomic_weights):
    """读取 CN4 多群不透明度，返回 OpacityDataStructure"""

    atomic_numbers = np.asarray(atomic_numbers)
    atomic_weights = np.asarray(atomic_weights)

    def read_values(f, n):
        """读取 Fortran (4E12.6) 数据"""

        values = []

        for _ in range((n + 3) // 4):
            line = f.readline().rstrip("\r\n")

            for i in range(0, len(line), 12):
                field = line[i:i + 12].strip()

                if field:
                    values.append(
                        float(field.replace("D", "E").replace("d", "E"))
                    )

        return np.asarray(values[:n], dtype=np.float64)

    with open(filepath, "r") as f:

        # 温度和密度点数
        line = f.readline()
        nt = int(line[:10])
        nr = int(line[10:20])

        # 跳过文件中的原子序数
        f.readline()

        # 元素数分数
        fracsp = np.array([
            float(x.replace("D", "E"))
            for x in f.readline()[21:].split()
        ])
        fracsp = fracsp / fracsp.sum()

        # 辐射群数
        ng = int(f.readline().split()[0])

        # 温度和离子数密度
        t = read_values(f, nt)
        nion = read_values(f, nr)

        # 跳过 12 个 EOS 二维矩阵
        for _ in range(12):
            for _ in range((nt * nr + 3) // 4):
                f.readline()

        # 辐射能群边界
        group_bounds = read_values(f, ng + 1)

        # 三维不透明度数据
        def read_opacity():
            return (
                read_values(f, nt * nr * ng)
                .reshape(ng, nr, nt)
                .transpose(2, 1, 0)
            )

        kappa_rosseland = read_opacity()
        kappa_planck_abs = read_opacity()
        kappa_planck_emiss = read_opacity()

    # 离子数密度转换为质量密度
    amu = 1.66053906660e-24

    rho = (
        nion
        * np.dot(fracsp, atomic_weights)
        * amu
    )

    # 创建多群不透明度对象
    opacity = OpacityDataStructure(str(filepath))

    opacity.meta_data.update({
        "format": "CN4",
        "ngroups": ng,
    })

    # 设置坐标和材料信息
    opacity.set_temperature(t)
    opacity.set_density(rho)
    opacity.set_element(atomic_numbers, atomic_weights)
    opacity.set_groups(group_bounds)

    # 存储材料数分数和原始离子数密度
    opacity.add_variable("atom_fraction", fracsp)
    opacity.add_variable("nion", nion)

    # 存储三种多群不透明度
    opacity.add_variable(
        "kappa_rosseland", kappa_rosseland
    )

    opacity.add_variable(
        "kappa_planck_abs", kappa_planck_abs
    )

    opacity.add_variable(
        "kappa_planck_emiss", kappa_planck_emiss
    )

    return opacity
