"""FLASH 按块存储的单元中心 HDF5 结果读取。"""

from pathlib import Path
import re

import numpy as np

from ..data import CellMesh, HydroSnapshot
from ._common import K_TO_EV, _elements


_FIELD_MAP = {
    "dens": ("mass_density", "g/cm^3"),
    "temp": ("temperature", "K"),
    "tele": ("electron_temperature", "K"),
    "tion": ("ion_temperature", "K"),
    "trad": ("radiation_temperature", "K"),
    "pele": ("electron_pressure", "dyn/cm^2"),
    "pion": ("ion_pressure", "dyn/cm^2"),
    "prad": ("radiation_pressure", "dyn/cm^2"),
    "eele": ("specific_electron_internal_energy", "erg/g"),
    "eion": ("specific_ion_internal_energy", "erg/g"),
    "erad": ("specific_radiation_energy", "erg/g"),
}
_RAW_UNITS = {
    "pres": "dyn/cm^2", "eint": "erg/g", "ener": "erg/g",
    "ye": "1", "sumy": "1", "gamc": "1", "game": "1", "magp": "dyn/cm^2",
}


def _text(value):
    if isinstance(value, (bytes, np.bytes_)):
        return value.decode("utf-8", errors="replace").rstrip("\x00 ").strip()
    return str(value).strip()


def _named_table(handle, name):
    if name not in handle:
        return {}
    table = handle[name][()]
    if not table.dtype.names or not {"name", "value"} <= set(table.dtype.names):
        raise ValueError(f"FLASH {name} 应包含 name/value 两个成员")
    return {
        _text(row["name"]).lower(): (
            _text(row["value"]) if isinstance(row["value"], (bytes, np.bytes_))
            else row["value"].item()
        ) for row in table.reshape(-1)
    }


def _sim_info(handle):
    if "sim info" not in handle:
        return {}
    rows = handle["sim info"][()]
    if not rows.size or not rows.dtype.names:
        return {}
    row = rows.reshape(-1)[0]
    return {
        name: _text(row[name]) if row.dtype[name].kind == "S" else row[name].item()
        for name in row.dtype.names
    }


def _interior_slices(shape, counts, ndim):
    if len(shape) != 4:
        raise ValueError(f"FLASH 字段应为 (block, z, y, x)，实际为 {shape}")
    slices = []
    for axis, (actual, expected) in enumerate(zip(shape[1:], reversed(counts))):
        extra = actual - expected
        if extra < 0 or extra % 2 or (axis < 3 - ndim and extra):
            raise ValueError(f"FLASH 字段形状 {shape} 与块内单元数 {counts} 不兼容")
        offset = extra // 2
        slices.append(slice(offset, offset + expected))
    return tuple(slices)


def _read_mesh(handle, scalars, runtime):
    for name in ("dimensionality", "nxb", "nyb", "nzb"):
        if name not in scalars:
            raise ValueError(f"缺少 FLASH integer scalar: {name}")
    for name in ("node type", "refine level", "bounding box"):
        if name not in handle:
            raise ValueError(f"缺少 FLASH 数据集: {name}")
    ndim = int(scalars["dimensionality"])
    counts = tuple(int(scalars[name]) for name in ("nxb", "nyb", "nzb"))
    if ndim not in (1, 2, 3) or min(counts) <= 0 or any(n != 1 for n in counts[ndim:]):
        raise ValueError(f"无效的 FLASH 维度/单元数: ndim={ndim}, counts={counts}")
    geometry = str(scalars.get("geometry", runtime.get("geometry", ""))).lower()
    source_coordinates = {
        "cartesian": ("x", "y", "z"),
        # FLASH 的柱坐标源顺序为 r, z, phi；CellMesh 将方位角命名为 theta。
        "cylindrical": ("r", "z", "theta"),
        "spherical": ("r", "theta", "phi"),
    }
    if geometry not in source_coordinates:
        raise NotImplementedError(f"暂不支持 FLASH 几何 {geometry!r}")
    coordinates = source_coordinates[geometry][:ndim]
    node_types = np.asarray(handle["node type"][()]).reshape(-1)
    block_count = node_types.size
    if int(scalars.get("globalnumblocks", block_count)) != block_count:
        raise NotImplementedError("文件未包含全部全局块，暂不支持 split-file 输出")
    leaf_ids = np.flatnonzero(node_types == 1)
    if not leaf_ids.size:
        raise ValueError("FLASH 文件没有有效的叶子网格块")
    levels = np.asarray(handle["refine level"][()]).reshape(-1)
    bounds_ds = handle["bounding box"]
    if levels.size != block_count or bounds_ds.shape not in (
        (block_count, 3, 2), (block_count, ndim, 2),
    ):
        raise ValueError("FLASH 网格块数量与 refine level/bounding box 不一致")
    bounds = bounds_ds[leaf_ids, :ndim, :].astype(float)
    cells_per_block = int(np.prod(counts))
    local_indices = np.indices(tuple(reversed(counts))).reshape(3, -1)
    centers, widths = {}, {}
    for axis, name in enumerate(coordinates):
        left = bounds[:, axis, 0]
        width = (bounds[:, axis, 1] - left) / counts[axis]
        centers[name] = (
            left[:, None] + (local_indices[2 - axis] + 0.5) * width[:, None]
        ).ravel()
        widths[name] = np.repeat(width, cells_per_block)
    mesh = CellMesh(
        centers, widths, geometry=geometry,
        level=np.repeat(levels[leaf_ids], cells_per_block),
        block_id=np.repeat(leaf_ids, cells_per_block),
        metadata={
            "block_count": block_count, "leaf_block_count": int(leaf_ids.size),
            "block_cell_counts": counts, "cell_order": "source block, z, y, x (x fastest)",
            "block_id_definition": "zero-based source HDF5 block row",
        },
    )
    return mesh, leaf_ids, counts


def _add_species(snapshot, read_field, species):
    if not species:
        return
    names = tuple(species)
    specs = np.asarray(list(species.values()), dtype=float)
    if specs.shape != (len(names), 2):
        raise ValueError("species 的每个值须为 (原子序数, 原子量)")
    numbers, weights = _elements(specs[:, 0], specs[:, 1])
    if len(set(numbers)) != len(numbers):
        raise ValueError("species 中的元素必须唯一；混合材料须先明确元素组成")
    fractions = np.column_stack([read_field(name) for name in names])
    if (
        not np.all(np.isfinite(fractions))
        or np.any(fractions < -1e-6) or np.any(fractions > 1 + 1e-6)
        or not np.allclose(fractions.sum(axis=1), 1, rtol=1e-5, atol=1e-6)
    ):
        raise ValueError("species 须包含完整的元素质量分数，且每个单元的分数和须为 1")
    snapshot.set_elements(numbers, weights)
    snapshot.add_field(
        "mass_fraction", fractions,
        metadata={"source_names": names, "source_unit": "1",
                  "fraction_type": "mass", "operation": "identity"},
    )
    number_fractions = fractions / weights
    number_fractions /= number_fractions.sum(axis=1, keepdims=True)
    snapshot.add_field(
        "number_fraction", number_fractions,
        metadata={"derived_from": ("mass_fraction", "atomic_weight"), "operation": "mass_to_number"},
    )


def read_flash_hydro(
    filepath, *, fields=None, species=None, temperature_unit="K", keep_raw=False,
) -> HydroSnapshot:
    """读取 FLASH 3/4 固定块布局的单元中心 HDF5 plotfile/checkpoint。

    fields 为 FLASH 原字段名列表，默认读取全部。species 可将纯元素质量
    分数字段映射为 (原子序数, 原子量 u)，例如 {"targ": (13, 26.9815386)}；
    须包含完整组成。不指定时不猜测材料成分。

    源温度默认 K，也可显式传入 eV；其他流体量按 CGS 读取。返回对象仅含
    有效叶子单元，裁掉对称 guard cells，网格保存为 CellMesh。未映射字段
    和源 pres/eint/ener 保存在 raw_fields；keep_raw=True 时保留全部选中源字段。
    """
    try:
        import h5py
    except ImportError as error:
        raise ImportError("读取 FLASH 需要 h5py，可安装 scidata[flash]") from error
    if temperature_unit not in ("K", "eV"):
        raise ValueError("temperature_unit 应为 K 或 eV")
    if isinstance(fields, str):
        raise TypeError("fields 应为原字段名列表，例如 ['dens', 'tele']")
    species = {} if species is None else dict(species)

    with h5py.File(filepath, "r") as handle:
        scalars, runtime = {}, {}
        for kind in ("integer", "real", "string", "logical"):
            scalars.update(_named_table(handle, f"{kind} scalars"))
            runtime.update(_named_table(handle, f"{kind} runtime parameters"))
        info = _sim_info(handle)
        if scalars.get("corners", False) or runtime.get("corners", False) or "_plt_crn_" in Path(filepath).name:
            raise NotImplementedError("暂不支持角点数据，请使用 cell-centered 输出")
        unit_system = str(runtime.get("unitsystem", "none")).lower()
        if unit_system not in ("none", "cgs"):
            raise NotImplementedError(f"暂不支持 FLASH 单位制 {unit_system}")
        mesh, leaf_ids, counts = _read_mesh(handle, scalars, runtime)
        if "unknown names" not in handle:
            raise ValueError("缺少 FLASH unknown names 数据集")
        names_array = handle["unknown names"][()]
        if names_array.ndim == 2:
            available = tuple(_text(b"".join(row)) for row in names_array)
        elif names_array.ndim == 1:
            available = tuple(_text(name) for name in names_array)
        else:
            raise ValueError("FLASH unknown names 必须是一维或二维字符串数组")
        if not available or any(not name for name in available) or len(set(available)) != len(available):
            raise ValueError("FLASH unknown names 为空或包含重复字段")
        selected = available if fields is None else tuple(fields)
        if any(not isinstance(name, str) for name in (*selected, *species)):
            raise ValueError("FLASH 字段名必须是字符串")
        selected = tuple(dict.fromkeys((*selected, *species)))
        missing = set(selected) - set(available)
        if missing:
            raise ValueError(f"FLASH 文件没有字段: {sorted(missing)}")
        cache = {}

        def read_field(name):
            if name not in cache:
                if name not in available or name not in handle:
                    raise ValueError(f"FLASH 字段数据集不存在: {name}")
                dataset = handle[name]
                if dataset.ndim != 4 or dataset.shape[0] != mesh.metadata["block_count"]:
                    raise ValueError(f"FLASH {name} 的网格块形状不匹配")
                interior = _interior_slices(dataset.shape, counts, mesh.ndim)
                cache[name] = dataset[(leaf_ids, *interior)].astype(float).ravel()
            return cache[name]

        snapshot = HydroSnapshot(
            mesh, time=scalars.get("time"), metadata={
                "filepath": str(filepath), "format": "FLASH-HDF5", "code": "FLASH",
                "step": scalars.get("nstep"), "source_temperature_unit": temperature_unit,
                "source_unit_system": unit_system,
                "flash": {"scalars": scalars, "runtime_parameters": runtime,
                          "sim_info": info, "available_fields": available},
            },
        )
        velocity_names = {
            "cartesian": ("velocity_x", "velocity_y", "velocity_z"),
            "cylindrical": ("velocity_r", "velocity_z", "velocity_theta"),
            "spherical": ("velocity_r", "velocity_theta", "velocity_phi"),
        }[mesh.geometry]
        field_map = dict(_FIELD_MAP)
        field_map.update(zip(("velx", "vely", "velz"), ((name, "cm/s") for name in velocity_names)))
        species_names = set(species)
        match = re.search(r"(?:^|\s)species=([^\s]+)", info.get("setup call", ""))
        if match:
            species_names.update(match.group(1).strip("\"'").split(","))

        for name in selected:
            target, source_unit = field_map.get(name, (None, _RAW_UNITS.get(name, "")))
            if name in species_names:
                source_unit = "1"
            if name in ("temp", "tele", "tion", "trad"):
                source_unit = temperature_unit
            values = read_field(name)
            metadata = {"source_name": name, "source_unit": source_unit, "unit_known": bool(source_unit)}
            if target is not None:
                factor = K_TO_EV if source_unit == "K" else 1.0
                unit = "eV" if source_unit == "K" else source_unit
                snapshot.add_field(target, values * factor, unit=unit, metadata={**metadata, "conversion_factor": factor})
            if target is None or keep_raw:
                snapshot.add_raw_field(name, values, ("cell",), unit=source_unit, metadata=metadata)

        multitemp = bool(set(available) & {
            "tion", "tele", "trad", "pion", "pele", "prad", "eion", "eele", "erad",
        }) or "FLASH_3T" in info.get("fflags", "")
        magnetic = any(name.startswith("mag") for name in available) or "MHD" in info.get("fflags", "").upper()
        for source, target, radiation in (
            ("pres", "material_pressure", "prad"),
            ("eint", "specific_internal_energy", "erad"),
            ("ener", "specific_total_energy", "erad"),
        ):
            if source not in selected or (source == "ener" and magnetic):
                continue
            if multitemp and radiation not in available:
                continue
            values = read_field(source)
            dependencies = [source]
            if multitemp:
                values = values - read_field(radiation)
                dependencies.append(radiation)
            snapshot.add_field(
                target, values,
                metadata={"source_names": tuple(dependencies),
                          "operation": "subtract" if multitemp else "identity"},
            )
        if {"ye", "sumy"} <= set(selected):
            ye, sumy = read_field("ye"), read_field("sumy")
            snapshot.add_field(
                "mean_charge", np.divide(ye, sumy, out=np.full_like(ye, np.nan), where=sumy > 0),
                metadata={"source_names": ("ye", "sumy"), "operation": "ye / sumy"},
            )
        _add_species(snapshot, read_field, species)
        return snapshot
