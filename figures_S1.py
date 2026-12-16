   
import sys, json
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from channels import compute

csv = sys.argv[1]
w = 5.0e3
f = np.geomspace(50e6, 350e6, 401)
f0 = 150e6
keys = {
    'scalar tilt and displacement': lambda R: R['scalar_common']['W'],
    'vector gradient': lambda R: R['W_vec_bound'],
    r'$\delta n$ gradient': lambda R: R['W_dn_same_bound'],
}
R0 = compute(csv, w, f0)
Rs = [compute(csv, w, fi) for fi in f]
curves = {k: np.array([fn(R) for R in Rs])/fn(R0) for k, fn in keys.items()}
                                                                                        
                                                                                                
cap0 = R0['W_conv_cap']
conv = np.array([R['W_conv'] for R in Rs])/cap0
env = np.array([R['W_conv_cap'] for R in Rs])/cap0

mpl.rcParams.update({"figure.figsize": (3.4, 2.7), "figure.dpi": 600, "savefig.dpi": 600,
                     "font.size": 8.0, "axes.labelsize": 8.0, "axes.linewidth": 0.6,
                     "xtick.labelsize": 7.0, "ytick.labelsize": 7.0, "legend.fontsize": 6.3,
                     "lines.linewidth": 1.4})
ink, ink2, grid = "#191919", "#666666", "#e5e5e5"
colors = ["#257de0", "#f47230", "#00b894", "#f2a600"]
styles = ["-", "-", "-", "-"]
fig, ax = plt.subplots()
for sp in ax.spines.values(): sp.set_color(ink2)
ax.tick_params(colors=ink2, labelcolor=ink)
ax.set_xscale("log"); ax.set_yscale("log")
ax.grid(True, which="major", color=grid, linewidth=0.4); ax.set_axisbelow(True)
ax.axvspan(110, 190, color="#bbbbbb", alpha=0.25, lw=0)
fm = f/1e6
for (k, y), c, ls in zip(curves.items(), colors[:3], styles):
    ax.plot(fm, y, color=c, ls=ls, label=k)
ax.plot(fm, env, color=colors[3], ls=(0, (4, 2)), label="uniform conversion, envelope")
ax.plot(fm, np.clip(conv, 1e-5, None), color=colors[3], lw=0.9, label="uniform conversion, phase-resolved")
ax.plot([150], [1], marker="o", ms=3.5, color=ink, ls="None")
ax.set_xlim(50, 350); ax.set_ylim(1e-4, 1e4)
ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
ax.set_xticks([50, 100, 150, 200, 300]); ax.set_xticklabels(["50", "100", "150", "200", "300"])
ax.set_xlabel("Frequency (MHz)"); ax.set_ylabel(r"$W(f)/W(150\,\mathrm{MHz})$")
ax.text(150, 1.6e-4, "LOFAR HBA", ha="center", va="bottom", fontsize=6.0, color=ink2)
ax.legend(loc="upper right", frameon=False, handlelength=2.2)
fig.savefig("fig_S1_fixed_profile.png", bbox_inches="tight")
slopes = {k: float(np.polyfit(np.log(fm), np.log(y), 1)[0]) for k, y in curves.items()}
json.dump({"frequency_MHz": fm.tolist(), "w_m": w, "normalization_MHz": 150.0,
           "curves": {**{k: v.tolist() for k, v in curves.items()},
                      "uniform conversion envelope / envelope(150 MHz)": env.tolist(),
                      "uniform conversion phase-resolved / envelope(150 MHz)": conv.tolist()},
           "fitted_log_slopes_50_350MHz": slopes,
           "notes": ["fixed IRI/IGRF profile, w and path; archived 150-MHz profile rescaled with frequency",
                     "the envelope is 2/(kbar w)^4; the phase-resolved weight is approximately the envelope times sin^2(chi)"]},
          open("fig_S1_fixed_profile.json", "w"), indent=1)
print(slopes)
