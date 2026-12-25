"""
Render the equations of the README as images, because the GitHub mobile app does not display LaTeX.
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
        r"$\left. +\, \dfrac{\ell(\ell+1)}{2r^2}\Psi_{\ell}(r, t) - \dfrac{1}{r}\Psi_{\ell}(r, t)\right) Y_{\ell,m}(\theta,\varphi)$",
    ],
    "eq_hhg": [r"$\hat{H} = \dfrac{1}{2}\hat{p}^2 + \hat{V}(\hat{x}) + E_0 \hat{x} f(t) \,\cos(\omega t)$"],
    "eq_two_level": [r"$\hat{H}=\dfrac{\omega_0}{2} \hat{\sigma}_z + \dfrac{B_0}{2} ( \hat{\sigma}_x \,\cos(\omega t) + \hat{\sigma}_y \,\sin(\omega t))$"],
    "eq_susceptibility": [
        r"$M^{(z)} \sim \partial E / \partial \omega_0$",
        r"$\chi_{\mathrm{m}}^{(zz)} \sim \partial^2 E / \partial \omega_0^2$",
    ],
}

plt.rcParams["mathtext.fontset"] = "cm"
for name, lines in equations.items():
    fig = plt.figure()
    fig.text(0, 0, "\n".join(lines), fontsize = 14, linespacing = 2.0, ha = "left", ma = "right" if name == "eq_hydrogen" else "left")
    # white background, so that the equations are readable in dark mode as well
    fig.savefig(Path(__file__).parent / (name + ".png"), dpi = 300, facecolor = "white", bbox_inches = "tight", pad_inches = 0.1)
    plt.close(fig)
