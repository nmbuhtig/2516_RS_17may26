import json
from pathlib import Path

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

mpl.rcParams.update({
    "figure.figsize": (3.4, 2.6),  
    "figure.dpi": 600,
    "savefig.dpi": 600,
    "font.size": 8.5,
    "axes.labelsize": 8.5,
    "axes.linewidth": 0.8,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7.0,
    "lines.linewidth": 1.2,
    "lines.markersize": 3.0,
    "grid.linewidth": 0.3,
})

OUTDIR = Path(".")  
OUTDIR.mkdir(parents=True, exist_ok=True)


f_ref = 150.0
f = np.geomspace(50.0, 350.0, 101)

                                                                                                           
R_f4 = (f_ref / f) ** 4                               
R_f6 = (f_ref / f) ** 6                                

lofar_hba = (110.0, 190.0)

fig1, ax1 = plt.subplots()
ax1.set_xscale("log")
ax1.set_yscale("log")
ax1.grid(True, which="major", alpha=0.3)
ax1.set_xlabel("Frequency (MHz)")
ax1.set_ylabel(r"$W_{\pm1}(f)/W_{\pm1}(150\,\mathrm{MHz})$")
ax1.axvspan(*lofar_hba, color="#bbbbbb", alpha=0.25, lw=0)
ax1.plot(f, R_f4, color="#257de0", label=r"conditional, $\Delta n_\perp\propto f^{0}$: $f^{-4}$")
ax1.plot(f, R_f6, color="#f47230", linestyle="--", label=r"conditional, $\Delta n_\perp\propto f^{-1}$: $f^{-6}$")
ax1.plot([f_ref], [1.0], marker="o", color="#191919", linestyle="None")
ax1.set_xlim(50, 350)
ax1.set_ylim(1e-3, 1e3)
ax1.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
ax1.set_xticks([50, 100, 150, 200, 300]); ax1.set_xticklabels(["50", "100", "150", "200", "300"])
ax1.text(150, 1.4e-3, "LOFAR HBA", ha="center", va="bottom", fontsize=6.5, color="#666666")
ax1.legend(loc="upper right", frameon=False)

fig1_png = OUTDIR / "fig_W_vs_f.png"
fig1.savefig(fig1_png, bbox_inches="tight")

fig1_json = {
    "figure": "W_vs_f",
    "parameters": {
        "f_ref_MHz": f_ref,
        "ordinate": "W(f)/W(150 MHz); conditional illustrative scalings, not calibrated",
        "bands_MHz": {"LOFAR_HBA": lofar_hba},
        "model_notes": [
            "f^-4: Eq. (W_scaling) with an assumed effective contrast Delta n_perp ~ f^0",
            "f^-6: Eq. (W_scaling) with an assumed effective contrast Delta n_perp ~ f^-1",
            "held fixed: path length, mode width, |B0|, magnetic geometry, mode overlap, longitudinal coherence"
        ],
    },
    "data": {
        "frequency_MHz": f.tolist(),
        "ratio_f4": R_f4.tolist(),
        "ratio_f6": R_f6.tolist(),
    },
}
with open(OUTDIR / "fig_W_vs_f.json", "w") as fp:
    json.dump(fig1_json, fp, indent=2)

L = 1000.0                        
z = np.linspace(0, L, 1200)      
z0 = 500.0                       
sigma = 120.0                    
kappa_amp = 1.0                 
db_slope = 0.025               
db_mod = 0.2                    

kappa = kappa_amp * np.exp(-((z - z0) ** 2) / (2 * sigma ** 2))

delta_beta = db_slope * (1.0 + db_mod * np.sin(2 * np.pi * z / L))
phi = np.cumsum(delta_beta) * (z[1] - z[0])  

integrand = kappa * np.cos(phi)

fig2, ax2 = plt.subplots()
ax2.grid(True, which="both", alpha=0.3)
ax2.set_xlabel("z (km)")
ax2.set_ylabel("Normalized units")

ax2.plot(z, kappa, label=r"$\kappa(z)$")
ax2.plot(z, phi / np.max(phi), linestyle=":", label=r"$\Phi(z)/\Phi(L)$")
ax2.plot(z, integrand, linestyle="--", label=r"$\mathrm{Re}\{\kappa(z)e^{i\Phi(z)}\}$")

ax2.set_xlim(0, L)
ymin = min(np.min(integrand), 0.0) - 0.05
ymax = max(np.max(kappa), 1.0) + 0.05
ax2.set_ylim(ymin, ymax)

ax2.legend(loc="upper left", frameon=False)

fig2_png = OUTDIR / "fig_phase_mismatch.png"
fig2.savefig(fig2_png, bbox_inches="tight")

fig2_json = {
    "figure": "phase_mismatch_coupling",
    "parameters": {
        "L_km": L,
        "z0_km": z0,
        "sigma_km": sigma,
        "kappa_amplitude": kappa_amp,
        "delta_beta_slope_rad_per_km": db_slope,
        "delta_beta_modulation_fraction": db_mod,
    },
    "data": {
        "z_km": z.tolist(),
        "kappa": kappa.tolist(),
        "delta_beta_rad_per_km": delta_beta.tolist(),
        "phi_radians": phi.tolist(),
        "integrand": integrand.tolist(),
    },
    "notes": [
        "Phi(z) is scaled in the plot for visualization.",
        "Stronger cancellation arises with larger mismatch slope or broader kernel."
    ],
}
with open(OUTDIR / "fig_phase_mismatch.json", "w") as fp:
    json.dump(fig2_json, fp, indent=2)

print("Saved:", fig1_png, OUTDIR / "fig_W_vs_f.json", fig2_png, OUTDIR / "fig_phase_mismatch.json")
