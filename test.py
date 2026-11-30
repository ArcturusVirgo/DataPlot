# ===========================================================================
# Field
# ===========================================================================
# from src.scidata.data.field import Field

# field = Field(
#     values=[[1, 2], [3, 4]],
#     dims=["x", "y"],
#     unit="m",
#     description="test field",
#     metadata={"source": "simulation"},
# )

# print(field)
# print(field.values)
# print(field.dims)
# print(field.unit)
# print(field.description)


# ===========================================================================
# Dataset
# ===========================================================================
# from src.scidata.data.dataset import Dataset

# dataset = Dataset()
# dataset.add_axis("x", [0, 1, 2, 3], unit="m", description="x axis")
# dataset.add_axis("y", [0, 1, 2, 3], unit="m", description="x axis")

# dataset.add_field("temperature", [3, 4, 5, 6], dims=["x"], unit="K", description="temperature field")

# print(dataset.get_field("x"))
# print(dataset.get_field("temperature").values)
# print(dataset["x"])
# print(dataset["temperature"])
# print(dataset.sizes)

# ===========================================================================
# Mesh
# ===========================================================================

# 该部分没有测试


# ===========================================================================
# EosTable
# ===========================================================================

# 该部分没有测试


# ===========================================================================
# OpacityTable
# ===========================================================================

# 该部分没有测试




# ===========================================================================
# read_cn4_eos
# ===========================================================================

from src.scidata.readers import read_cn4_eos

read_cn4_eos('./data/al-imx-003.cn4', atomic_numbers=[13], atomic_weights=[26.9815385])


# ===========================================================================
# read_cn4_opacity
# ===========================================================================

from src.scidata.readers import read_cn4_opacity

read_cn4_opacity('./data/al-imx-003.cn4', atomic_numbers=[13], atomic_weights=[26.9815385])








