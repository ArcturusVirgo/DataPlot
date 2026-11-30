"""演示从 CN4 文件读取多群不透明度，使用项目源码。"""

from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from scidata.readers import read_cn4_opacity


if __name__ == "__main__":
    opacity = read_cn4_opacity(
        PROJECT_ROOT / "data" / "al-imx-003.cn4",
        atomic_numbers=[13],
        atomic_weights=[26.9815385],
    )

    print("数据类型:", type(opacity).__name__)
    print("参数轴长度:", opacity.sizes)
    print("能群数:", opacity.energy_group_count)
    print("光子能群边界 (eV):", opacity.photon_energy_edges)
    print("可用物理量:", list(opacity.fields))

    absorption = opacity.get_field("planck_absorption_opacity")
    print("Planck 吸收不透明度维度:", absorption.dims)
    print("Planck 吸收不透明度形状:", absorption.values.shape)
    print("Planck 吸收不透明度单位:", absorption.unit)
    print("第一个温度、密度下的多群值:", absorption.values[0, 0, :])
