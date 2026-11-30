
from .spectrum import get_opacity_spectrum


def plot_opacity_spectrum(ax, opacity, temperature, density):

    spectrum = get_opacity_spectrum(
        opacity, temperature, density
    )

    names = {
        "kappa_rosseland": "Rosseland",
        "kappa_planck_abs": "Planck absorption",
        "kappa_planck_emiss": "Planck emission"
    }

    for name, label in names.items():
        if name in spectrum:
            ax.stairs(
                spectrum[name],
                edges=spectrum["energy_edges"],
                baseline=None,
                label=label
            )

    ax.set_xscale("log")
    ax.set_yscale("log")

    ax.set_xlabel("Photon energy (eV)")
    ax.set_ylabel(r"Opacity (cm$^2$/g)")

    ax.set_title(
        f"T = {spectrum['temperature']:.4g} eV, "
        + rf"$\rho$ = {spectrum['density']:.4g} g/cm$^3$"
    )

    ax.legend()

    return ax
