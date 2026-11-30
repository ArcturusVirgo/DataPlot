from pathlib import Path
import numpy as np


AVOGADRO = 6.02214076e23


class EOSDataStructure:
    def __init__(self):
        self.origin_filepath = None
        self.meta_data = {}
        self.t_num = None
        self.rho_num = None
        self.elem_num = None
        self.atomic_number_list = None
        self.atomic_weight_list = None
        self.atom_number_per_molecule_list = None
        self.t_list = None
        self.rho_list = None
        self.pion = None
        self.pele = None
        self.eion = None
        self.eele = None
        self.ave_charge = None
        self.ave_charge_tot = None
        self.other_data = {}

    def validate(self):
        """Validate dimensions of the shared EOS fields."""
        nt, nr, ne = self.t_num, self.rho_num, self.elem_num
        if not all(isinstance(n, (int, np.integer)) and n > 0
                   for n in (nt, nr, ne)):
            raise ValueError('t_num, rho_num, elem_num 必须是正整数')
        for name, n in (
            ('t_list', nt), ('rho_list', nr),
            ('atomic_number_list', ne), ('atomic_weight_list', ne),
        ):
            arr = getattr(self, name)
            if arr is None or np.shape(arr) != (n,):
                raise ValueError(f'{name} 的形状应为 ({n},), 实际为 {np.shape(arr)}')
        if (self.atom_number_per_molecule_list is not None
                and np.shape(self.atom_number_per_molecule_list) != (ne,)):
            raise ValueError('atom_number_per_molecule_list 的长度必须等于 elem_num')
        for name in ('pion', 'pele', 'eion', 'eele', 'ave_charge_tot'):
            arr = getattr(self, name)
            if arr is None or np.shape(arr) != (nt, nr):
                raise ValueError(f'{name} 的形状应为 ({nt}, {nr}), 实际为 {np.shape(arr)}')
        if self.ave_charge is None or np.shape(self.ave_charge) != (nt, nr, ne):
            raise ValueError(f'ave_charge 的形状应为 ({nt}, {nr}, {ne}), 实际为 {np.shape(self.ave_charge)}')
        return True


class FEOSParser(EOSDataStructure):
    """Parse FEOS fixed-width 15-character ASCII numbers into common fields."""

    def __init__(self, filepath):
        super().__init__()
        self.origin_filepath = str(filepath)
        self.parse_file()
        self.validate()

    def parse_file(self):
        raw = Path(self.origin_filepath).read_text(encoding='ascii')
        # Original FEOSParser treats the file as one continuous fixed-width
        # stream; preserve that convention to avoid incorrect token splits.
        raw = raw.replace('\r', '').replace('\n', '')
        if len(raw) % 15 != 0:
            raise ValueError('FEOS 文件总字符数不是 15 的整数倍，请检查固定宽度格式')

        def parse_float(field):
            v = field.strip().replace('D', 'E').replace('d', 'E')
            if not v:
                raise ValueError('FEOS 文件出现空的 15 字符数值字段')
            return float(v)

        values = np.fromiter(
            (parse_float(raw[i:i + 15]) for i in range(0, len(raw), 15)),
            dtype=np.float64,
        )
        if len(values) < 20:
            raise ValueError('FEOS 文件不足 20 个头部参数')

        nr, nt, ne = (int(values[1]), int(values[2]), int(values[3]))
        if min(nr, nt, ne) <= 0:
            raise ValueError('FEOS 网格尺寸或元素数量非法')

        self.rho_num, self.t_num, self.elem_num = nr, nt, ne
        self.meta_data = {
            'format': 'FEOS',
            'fileversion': float(values[0]),
            'RhoRef': float(values[6]),
            'TRef': float(values[7]),
            'BulkModulusRef': float(values[8]),
            'SESAMEnumber': int(values[9]),
            'ElectronOffset': float(values[10]),
            'IonOffset': float(values[11]),
            'Ecoh': float(values[12]),
            'units': {
                't_list': 'eV', 'rho_list': 'g/cm^3',
                'pion': 'J/cm^3', 'pele': 'J/cm^3',
                'eion': 'J/g', 'eele': 'J/g',
                'ave_charge': '1', 'ave_charge_tot': '1',
            },
            'conversion': 'FEOS 压强和比能按原 export_txt 的 1e-7 系数转换',
            'stoichiometry_note': 'atom_number_per_molecule_list 直接取 FEOS X；请确认 X 在源文件中确实表示每分子的原子数，而非组分分数',
        }
        idx = 20

        def take(n, name):
            nonlocal idx
            if idx + n > len(values):
                raise ValueError(f'FEOS 读取 {name} 时数据不足: 需要 {n} 个值')
            result = values[idx:idx + n].copy()
            idx += n
            return result

        self.atomic_weight_list = take(ne, 'A')
        z_values = take(ne, 'Z')
        if not np.allclose(z_values, np.rint(z_values)):
            raise ValueError('FEOS Z 原子序数包含非整数')
        self.atomic_number_list = np.rint(z_values).astype(np.int64)
        self.atom_number_per_molecule_list = take(ne, 'X')
        self.rho_list = take(nr, 'Rho')
        self.t_list = take(nt, 'T')

        def read_matrix(name):
            # FEOS writes temperature in the outer loop, density in the inner.
            return take(nr * nt, name).reshape(nt, nr).copy()

        names = (
            'P', 'E', 'S', 'F',
            'Pe', 'Ee', 'Se', 'Fe',
            'Pi', 'Ei', 'Si', 'Fi',
            'PTF', 'ETF', 'STF', 'FTF',
            'Qtot',
        )
        matrices = {name: read_matrix(name) for name in names}
        factor = 1e-7  # FEOS raw pressure: erg/cm^3; specific energy: erg/g
        self.pion = matrices['Pi'] * factor
        self.pele = matrices['Pe'] * factor
        self.eion = matrices['Ei'] * factor
        self.eele = matrices['Ee'] * factor
        self.ave_charge_tot = matrices['Qtot'].copy()

        q_size = nr * nt * ne
        q = None
        if len(values) - idx >= q_size:
            # Original loop: j(temperature), i(density), k(element).
            q = take(q_size, 'Q').reshape(nt, nr, ne).copy()
        elif len(values) != idx:
            raise ValueError('FEOS 文件末尾的 Q 数组不完整')
        self.ave_charge = q

        self.other_data = {}
        if idx < len(values):
            self.other_data['trailing_values'] = values[idx:].copy()


class CN4Parser(EOSDataStructure):
    _ATOMIC_MASSES = {13: 26.9815385}

    def __init__(self, filepath):
        super().__init__()
        self.origin_filepath = str(filepath)
        self.parse_file()
        self.validate()

    @staticmethod
    def _read_values(f, n):
        # 按照 Fortran (4E12.6) 格式读取
        values = []

        for _ in range((n + 3) // 4):
            line = f.readline().rstrip('\r\n')

            for k in range(0, len(line), 12):
                field = line[k:k + 12].strip()
                if field:
                    values.append(float(field.replace('D', 'E')))

        return np.asarray(values[:n], dtype=np.float64)

    def parse_file(self):
        with open(self.origin_filepath, 'r') as f:

            # 网格数量 (2I10)
            line = f.readline()
            nt = int(line[:10])
            nr = int(line[10:20])

            # 原子序数 (A21, 5I10)
            line = f.readline()[21:]
            z = []
            for temp in line.split():
                z.append(int(temp))
            z = np.array(z)
            ne = len(z)

            # 相对分数 (A21, 1P5E10.2)
            line = f.readline()[21:]
            fracsp = []
            for temp in line.split():
                fracsp.append(float(temp))
            fracsp = np.array(fracsp)

            # 忽略群数
            f.readline()

            # 温度和离子数密度
            t = self._read_values(f, nt)
            nion = self._read_values(f, nr)

            # 二维数据，温度索引变化最快
            def matrix():
                return self._read_values(f, nr * nt).reshape(nr, nt).T

            zbar = matrix()
            dzdt = matrix()
            pion = matrix()
            pele = matrix()
            dpidt = matrix()
            dpedt = matrix()
            eion = matrix()
            eele = matrix()
            cvion = matrix()
            cvele = matrix()
            deidn = matrix()
            deedn = matrix()

        # 转换为统一 EOSDataStructure
        self.t_num = nt
        self.rho_num = nr
        self.elem_num = ne

        self.atomic_number_list = z
        self.atomic_weight_list = [self._ATOMIC_MASSES[an] for an in z]

        self.atom_number_per_molecule_list = None
        self.t_list = t
        self.rho_list = nion
        self.pion = pion
        self.pele = pele
        self.eion = eion
        self.eele = eele

        self.ave_charge_tot = zbar
        if (self.elem_num !=1):
            raise Exception('目前仅仅支持一个元素的')
        self.ave_charge = np.zeros((nt, nr, ne))
        self.ave_charge[:, :, 0] = self.ave_charge_tot[:, :]

        self.meta_data = {
            "format": "CN4",
        }

        self.other_data = {
            "Nion": nion,
            "fracsp": fracsp,
            "dzdt": dzdt,
            "dpidt": dpidt,
            "dpedt": dpedt,
            "cvion": cvion,
            "cvele": cvele,
            "deidn": deidn,
            "deedn": deedn
        }


class CustomParser(EOSDataStructure):
    def __init__(self, filepath):
        super().__init__()
        self.origin_filepath = filepath

        self.parse_file()
        self.validate()

    def parse_file(self):
        data = {}
        with open(self.origin_filepath, "r") as f:
            while True:
                line = f.readline()

                if not line:
                    break

                if not line.startswith("#"):
                    continue

                _, name, rows, cols = line.split()
                rows, cols = int(rows), int(cols)

                matrix = np.array([
                    np.fromstring(f.readline(), sep=" ")
                    for _ in range(rows)
                ])

                data[name] = matrix.reshape(rows, cols)

        self.t_list = data['t_grid'].flatten()
        self.t_num = len(self.t_list)
        self.rho_list = data['rho_grid'].flatten()
        self.rho_num = len(self.rho_list)
        self.pion = data['p_i'] * 1e-7  # erg/cm^3 -> J/cm^3
        self.pele = data['p_e'] * 1e-7  # erg/cm^3 -> J/cm^3
        self.eion = data['e_i'] * 1e-7  # erg/cm^3 -> J/cm^3
        self.eele = data['e_e'] * 1e7  # erg/cm^3 -> J/cm^3
        self.ave_charge_tot = data['zbar']

        self.elem_num = 1
        self.atomic_number_list = np.array([13])
        self.atomic_weight_list = np.array([27])
        self.atom_number_per_molecule_list = None
        self.ave_charge = np.zeros((self.t_num, self.rho_num, self.elem_num))
        self.ave_charge[:, :, 0] = self.ave_charge_tot[:, :]   



if __name__ == '__main__':
    import matplotlib.pyplot as plt
    from plot_utils import plot_contour_with_slices

    eos_flash = CN4Parser('./al-imx-003.cn4')

    eos_feos = FEOSParser('/home/virgo/Project/FEOS/EOS-Data/Al.feos')
    eos_feos.rho_list = eos_feos.rho_list / 26.98 * AVOGADRO
    
    eos_feos_custom = CustomParser('./EOS-Data/feos_eos.txt')
    eos_feos_custom.rho_list = eos_feos_custom.rho_list / 26.98 * AVOGADRO


    value_name = 'pele'  # 'pion' 'pele' 'eion' 'eele' 'ave_charge_tot'
    slice_x = 32
    slice_y = 1e20
    xlog = True
    ylog = True
    zlog = True  # True False
    show_grid_points=True

    plot_1 = plot_contour_with_slices(
        x=eos_feos_custom.t_list,
        y=eos_feos_custom.rho_list,
        z=getattr(eos_feos_custom, value_name),
        slice_x=slice_x,
        slice_y=slice_y,
        x_log=xlog,
        y_log=ylog,
        z_log=zlog,
        # x_lim=(eos2.t_list.min(), eos2.t_list.max()),
        # y_lim=(eos2.rho_list.min(), eos2.rho_list.max()),
        show_grid_points=show_grid_points,
        note=f'FEOS LIB \n {value_name.upper()}',
    )


    plot_2 = plot_contour_with_slices(
        x=eos_flash.t_list,
        y=eos_flash.rho_list,
        z=getattr(eos_flash, value_name),
        slice_x=slice_x,
        slice_y=slice_y,
        x_log=xlog,
        y_log=ylog,
        z_log=zlog,
        # x_lim=(eos2.t_list.min(), eos2.t_list.max()),
        # y_lim=(eos2.rho_list.min(), eos2.rho_list.max()),
        show_grid_points=show_grid_points,
        note=f'FLASH DATA \n {value_name.upper()}',
    )

    Amean = 26.9815
    Zmean = 13.0

    rho_ref = Amean / (9.0 * Zmean**0.3)
    b = 0.6 * Zmean**(1.0 / 9.0)

    n = np.logspace(np.log10(eos_flash.rho_list.min()), np.log10(eos_flash.rho_list.max()), 500)
    rho = n / 6.02214076e23 * Amean

    xi = rho / rho_ref

    Tm = 0.32 * xi**(2.0*b + 10.0/3.0) / (1.0 + xi)**4
    Td = (1.68 / (Zmean + 22.0)) * xi**(b + 2.0) / (1.0 + xi)**2

    for plot_obj in [plot_1, plot_2]:
        fig, axlb, axlt, axrb, axrt = plot_obj
        temp_xlim = axlb.dataLim.x0, axlb.dataLim.x1

        axlb.plot(Tm, n)
        axlb.plot(Td / 3.0, n)

        axlb.set_xlim(*temp_xlim)

    plt.show()