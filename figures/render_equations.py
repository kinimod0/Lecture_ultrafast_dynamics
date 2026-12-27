"""Render the equations of the README as images, because the GitHub mobile app does not display LaTeX.

Usage: python figures/render_equations.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# file name: lines of the equation
equations = {
    "eq_hydrogen": [
        r"$\hat{H}_0\Psi_{\ell}(r, t)Y_{\ell,m}(\theta,\varphi) = \left(-\dfrac{1}{2 r^2}\dfrac{\partial}{\partial r}\left(r^2 \dfrac{\partial}{\partial r} \Psi_{\ell}(r, t) \right)\right.$",
        r"$+\, \dfrac{\ell(\ell+1)}{2r^2}\Psi_{\ell}(r, t)$",
        r"$\left. -\dfrac{1}{r}\Psi_{\ell}(r, t)\right) Y_{\ell,m}(\theta,\varphi)$",
    ],
    "eq_hhg": [r"$\hat{H} = \dfrac{1}{2}\hat{p}^2 + \hat{V}(\hat{x}) + E_0 \hat{x} f(t) \,\cos(\omega t)$"],
    "eq_hubbard": [
        r"$\hat{H} = -\sum_{\sigma}(\hat{c}^{\dagger}_{1\sigma}\hat{c}_{2\sigma} + \hat{c}^{\dagger}_{2\sigma}\hat{c}_{1\sigma}) + U\sum_{i}\hat{n}_{i\uparrow}\hat{n}_{i\downarrow}$"
    ],
    "eq_lindblad": [
        r"$\frac{\mathrm{d}\hat{\rho}}{\mathrm{d}t} = -\mathrm{i}[\hat{H},\hat{\rho}] + \sum_{j}(\hat{L}_j\hat{\rho}\hat{L}_j^{\dagger} - \frac{1}{2}\{\hat{L}_j^{\dagger}\hat{L}_j,\hat{\rho}\})$"
    ],
    "eq_floquet_graphene": [
        r"$g(\mathbf{k},t) = \sum_{j=1}^{3}\mathrm{e}^{\mathrm{i}(\mathbf{k}+\mathbf{A}(t))\cdot\mathbf{d}_j}$"
    ],
    "eq_two_level": [
        r"$\hat{H}=\dfrac{\omega_0}{2} \hat{\sigma}_z + \dfrac{B_0}{2} ( \hat{\sigma}_x \,\cos(\omega t) + \hat{\sigma}_y \,\sin(\omega t))$"
    ],
    "eq_susceptibility": [
        r"$M^{(z)} = -\partial \varepsilon / \partial \omega_0$",
        r"$\chi_{\mathrm{m}}^{(zz)} = -\partial^2 \varepsilon / \partial \omega_0^2$",
    ],
}

# The following lines of these equations start behind the opening bracket of the first line.
# Its position is the width of the first expression without the width of the second one.
indents = {
    "eq_hydrogen": (
        r"$\hat{H}_0\Psi_{\ell}(r, t)Y_{\ell,m}(\theta,\varphi) = \left(\dfrac{1}{2 r^2}\right.$",
        r"$\dfrac{1}{2 r^2}$",
    ),
}

fontsize = 14
line_height = 2.7 * fontsize  # in points

plt.rcParams["mathtext.fontset"] = "cm"


def text_width(fig: plt.Figure, text: str) -> float:
    """Calculate the width of a text.

    Args:
        fig: Figure used for the measurement, it is not changed.
        text: Text to measure.

    Returns:
        Width in points.
    """
    artist = fig.text(0, 0, text, fontsize=fontsize)
    width = artist.get_window_extent().width * 72 / fig.dpi
    artist.remove()
    return width


for name, lines in equations.items():
    fig = plt.figure()
    indent = 0
    if name in indents:
        indent = text_width(fig, indents[name][0]) - text_width(fig, indents[name][1])
    for i, line in enumerate(lines):
        # from points to fractions of the figure
        x = (indent if i > 0 else 0) / (72 * fig.get_figwidth())
        y = -i * line_height / (72 * fig.get_figheight())
        fig.text(x, y, line, fontsize=fontsize)
    # white background, so that the equations are readable in dark mode as well
    fig.savefig(
        Path(__file__).parent / (name + ".png"), dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.1
    )
    plt.close(fig)
