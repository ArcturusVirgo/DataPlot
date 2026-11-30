import matplotlib.pyplot as plt


from DataParser.eos.parser.cn4 import read_cn4_eos

from DataParser.opacity.parser.cn4 import read_cn4_opacity
from DataParser.opacity.parser.tops import read_tops_opacity
from DataParser.opacity.spectrum import get_opacity_spectrum
from DataParser.hydro.parser.flash import read_flash_hydro
from DataParser.hydro.plot import plot_pcolormesh

# eos = read_cn4_eos(
#     filepath="./Al/al-imx-003.cn4",
#     atomic_numbers=[13],
#     atomic_weights=[26.9815385]
# )

# opacity1 = read_cn4_opacity(
#     filepath="./Al/ionmxout.cn4",
#     # filepath="./Al/al-imx-003.cn4",
#     atomic_numbers=[13],
#     atomic_weights=[26.9815385]
# )


# opacity2 = read_cn4_opacity(
#     # filepath="./Al/ionmxout.cn4",
#     filepath="./Al/al-imx-003.cn4",
#     atomic_numbers=[13],
#     atomic_weights=[26.9815385]
# )

# opacity3 = read_tops_opacity(
#     filepath="./Al/Al-Opacity-TOPS.tops",
#     atomic_numbers=[13],
#     atomic_weights=[26.9815385],

#     last_group_edge_eV=1e5
# )

# res1 = get_opacity_spectrum(opacity1, 500, 0.01)
# res2 = get_opacity_spectrum(opacity2, 500, 0.01)
# res3 = get_opacity_spectrum(opacity3, 500, 0.01)

fig = plt.figure()
ax = fig.add_subplot()
# ax.stairs(res3['kappa_planck_abs'], edges=res3['energy_edges'], baseline=None, label=f'{res3["temperature"]}-{res3["density"]}-TOPS')
# ax.stairs(res2['kappa_planck_abs'], edges=res2['energy_edges'], baseline=None, label=f'{res2["temperature"]}-{res2["density"]}-FLASH')
# ax.set_xscale('log')
# ax.set_yscale('log')
# ax.legend()

hydro = read_flash_hydro("./Other/lasslab_hdf5_plt_cnt_0013")
plot_pcolormesh(ax, hydro, "tele", cmap="jet")

plt.show()
