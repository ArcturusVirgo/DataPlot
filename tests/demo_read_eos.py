"""演示从 CN4 文件读取 EOS 数据，使用项目源码，无须预先安装 scidata。"""

from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from scidata.readers import read_cn4_eos


if __name__ == "__main__":
    eos = read_cn4_eos(
        PROJECT_ROOT / "data" / "al-imx-003.cn4",
        atomic_numbers=[13],
        atomic_weights=[26.9815385],
    )

    print("数据类型:", type(eos).__name__)
    print("参数轴长度:", eos.sizes)
    print("温度前 5 项 (eV):", eos["temperature"][:5])
    print("质量密度前 5 项 (g/cm^3):", eos["mass_density"][:5])
    print("原子序数:", eos["atomic_number"])
    print("可用物理量:", list(eos.fields))

    pressure = eos.get_field("electron_pressure")
    print("电子压强维度:", pressure.dims)
    print("电子压强形状:", pressure.values.shape)
    print("电子压强单位:", pressure.unit)
    print("电子压强前 3×3 项:\n", pressure.values[:3, :3])
