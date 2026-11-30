
import re
from pathlib import Path

import numpy as np

from ..data import OpacityDataStructure


def read_tops_opacity(
    filepath,
    atomic_numbers,
    atomic_weights,
    last_group_edge_eV=None
):
    """
    解析 Los Alamos TOPS 多群不透明度数据。

    Parameters
    ----------
    filepath : str
        TOPS 数据文件路径
    atomic_numbers : array_like
        原子序数，顺序与 TOPS 文件一致
    atomic_weights : array_like
        原子量，单位 u
    last_group_edge_eV : float, optional
        最后一个能群的上边界，单位 eV。
        不指定则使用 np.inf。

    Returns
    -------
    OpacityDataStructure
    """

    # --------------------------------------------------
    # 读取文本
    # --------------------------------------------------

    if Path(filepath).suffix.lower() in (".html", ".htm"):
        from bs4 import BeautifulSoup

        with open(filepath, "r") as f:
            soup = BeautifulSoup(f, "html.parser")

        code = soup.find("code")

        lines = [
            " ".join(node.text.split("\xa0")).strip()
            for node in code.contents[0::2]
        ]

    else:
        with open(filepath, "r") as f:
            lines = [line.strip() for line in f]

    lines = [line for line in lines if line]

    # --------------------------------------------------
    # 基础读取函数
    # --------------------------------------------------

    def find_line(prefix):
        return next(
            i for i, line in enumerate(lines)
            if line.startswith(prefix)
        )

    def read_grid(index, count):
        values = []
        i = index + 1

        while len(values) < count:
            values.extend(
                np.fromstring(
                    lines[i].replace("D", "E"),
                    sep=" "
                )
            )
            i += 1

        return np.asarray(values[:count])

    def grid_count(index):
        return int(re.findall(r"\d+", lines[index])[-1])

    # --------------------------------------------------
    # 温度、密度、能群网格
    # --------------------------------------------------

    it = find_line("Temperature grid used")
    ir = find_line("Density grid used")
    ig = find_line("Photon")

    nt = grid_count(it)
    nr = grid_count(ir)
    ng = grid_count(ig)

    # TOPS: keV -> eV
    t = read_grid(it, nt) * 1e3

    # TOPS: g/cm^3
    rho = read_grid(ir, nr)

    # TOPS 提供 Ng 个能群下边界
    group_edges = read_grid(ig, ng) * 1e3

    if last_group_edge_eV is None:
        last_group_edge_eV = np.inf

    group_edges = np.append(
        group_edges, last_group_edge_eV
    )

    # --------------------------------------------------
    # 材料组成
    # --------------------------------------------------

    atomic_numbers = np.asarray(atomic_numbers)
    atomic_weights = np.asarray(atomic_weights)

    im = find_line("No. Fraction")

    fractions = np.array([
        float(lines[im + i + 1].split()[0])
        for i in range(len(atomic_numbers))
    ])

    fractions /= fractions.sum()

    # 计算离子数密度
    amu = 1.66053906660e-24

    mean_atomic_mass = np.dot(
        fractions, atomic_weights
    )

    nion = rho / (mean_atomic_mass * amu)

    # --------------------------------------------------
    # 灰不透明度及平均自由电子数
    # --------------------------------------------------

    gray_headers = [
        i for i, line in enumerate(lines)
        if line.startswith("Density")
        and "Ross opa" in line
        and "Planck opa" in line
    ]

    gray_tables = np.array([
        [
            np.fromstring(
                lines[i + j + 1].replace("D", "E"),
                sep=" "
            )
            for j in range(nr)
        ]
        for i in gray_headers
    ])

    # (Nt, Nrho)
    kappa_rosseland_gray = gray_tables[:, :, 1]
    kappa_planck_gray = gray_tables[:, :, 2]
    zbar = gray_tables[:, :, 3]
    z2bar = gray_tables[:, :, 4]

    # --------------------------------------------------
    # 多群不透明度
    # --------------------------------------------------

    # 定位多群不透明度数据块
    pos = next(
        i + 1 for i, line in enumerate(lines)
        if line.lower().startswith("multigroup opacities")
    )

    # 数据形状 (Nt, Nrho, Ng, 3)
    multigroup = np.empty((nt, nr, ng, 3))

    for it in range(nt):
        for ir in range(nr):

            # 跳过当前温度、密度对应的标题行
            pos += 1

            # 读取 Ng 行，每行3列：
            # 光子群下边界、Rosseland、Planck
            for ig in range(ng):
                multigroup[it, ir, ig] = np.fromstring(
                    lines[pos].replace("D", "E"),
                    sep=" "
                )
                pos += 1

    # 提取不透明度
    kappa_rosseland = multigroup[:, :, :, 1]
    kappa_planck_abs = multigroup[:, :, :, 2]


    # (Nt, Nrho, Ng)
    kappa_rosseland = multigroup[:, :, :, 1]
    kappa_planck_abs = multigroup[:, :, :, 2]

    # --------------------------------------------------
    # 创建 OpacityDataStructure
    # --------------------------------------------------

    opacity = OpacityDataStructure(str(filepath))

    opacity.meta_data.update({
        "format": "TOPS",
        "ngroups": ng,
        "last_group_edge_eV": last_group_edge_eV,
    })

    opacity.set_temperature(t)
    opacity.set_density(rho)
    opacity.set_element(
        atomic_numbers,
        atomic_weights
    )
    opacity.set_groups(group_edges)

    # 材料组成
    opacity.add_variable(
        "atom_fraction", fractions
    )

    opacity.add_variable(
        "nion", nion
    )

    # 灰不透明度
    opacity.add_variable(
        "kappa_rosseland_gray",
        kappa_rosseland_gray,
        dims=("t", "rho"),
        unit="cm^2/g"
    )

    opacity.add_variable(
        "kappa_planck_gray",
        kappa_planck_gray,
        dims=("t", "rho"),
        unit="cm^2/g"
    )

    # 电离信息
    opacity.add_variable(
        "zbar", zbar,
        dims=("t", "rho"),
        unit="1"
    )

    opacity.add_variable(
        "z2bar", z2bar,
        dims=("t", "rho"),
        unit="1"
    )

    # 多群不透明度
    opacity.add_variable(
        "kappa_rosseland",
        kappa_rosseland
    )

    opacity.add_variable(
        "kappa_planck_abs",
        kappa_planck_abs
    )

    return opacity
