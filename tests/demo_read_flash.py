"""演示读取 FLASH 流体快照，使用项目源码；需要 h5py。"""

from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from scidata.readers import read_flash_hydro


if __name__ == "__main__":
    hydro = read_flash_hydro(
        PROJECT_ROOT / "data" / "lasslab_hdf5_plt_cnt_0013",
    )

    print("数据类型:", type(hydro).__name__)
    print("快照时间 (s):", hydro.time)
    print("坐标系:", hydro.geometry)
    print("空间维数:", hydro.ndim)
    print("有效单元数:", hydro.cell_count)
    print("叶子块数量:", hydro.mesh.metadata["leaf_block_count"])
    print("可用物理量:", list(hydro.fields))
    print("保留的源字段:", list(hydro.raw_fields))

    for name in hydro.coordinate_names:
        print(f"{name} 单元中心前 5 项 ({hydro.mesh.units[name]}):", hydro.mesh.centers[name][:5])

    temperature = hydro.get_field("electron_temperature")
    print("电子温度形状:", temperature.values.shape)
    print("电子温度单位:", temperature.unit)
    print("电子温度前 5 项:", temperature.values[:5])
