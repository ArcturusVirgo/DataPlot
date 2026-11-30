"""EOS 状态查询和参数曲线提取。"""

from ._query import _get_curve, _get_point


def get_eos_point(
    eos, field, temperature, mass_density, *, coordinate_scale="linear", bounds="raise",
):
    """获取指定温度 (eV)、质量密度 (g/cm^3) 下的物理量，返回结果字典。

    标量场的 values 是零维数组；元素等附加维度保留。coordinate_scale
    为 linear/log，log 只转换坐标，不对物理量取对数。bounds 为 raise/clip。
    coordinates 记录实际查询坐标，metadata 中保留请求坐标。
    """
    return _get_point(
        eos, field, {"temperature": temperature, "mass_density": mass_density},
        coordinate_scale=coordinate_scale, bounds=bounds,
    )


def get_eos_curve(
    eos, field, *, temperature=None, mass_density=None, samples=None,
    coordinate_scale="linear", bounds="raise",
):
    """固定温度或密度，提取另一参数方向的曲线，返回结果字典。

    temperature/mass_density 必须且只能提供一个。samples 指定变化轴采样点，
    默认使用原表坐标；保留输入顺序及元素等附加维度，不修改原表。
    """
    if (temperature is None) == (mass_density is None):
        raise ValueError("temperature 和 mass_density 必须且只能指定一个固定值")
    
    if temperature is None:
        # 固定密度，沿温度采样
        fixed, varying = {"mass_density": mass_density}, "temperature"
    else:
        # 固定温度，沿密度采样
        fixed, varying = {"temperature": temperature}, "mass_density"
        
    return _get_curve(
        eos, field, fixed=fixed, varying=varying, samples=samples,
        coordinate_scale=coordinate_scale, bounds=bounds,
    )
