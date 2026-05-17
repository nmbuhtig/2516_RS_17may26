import argparse
import numpy as np
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def gaussian_window(z, z0, sigma):
    return np.exp(-0.5 * ((z - z0) / sigma) ** 2)


def tophat_window(z, z0, sigma):
    half_width = 1.1775 * sigma
    return ((z >= (z0 - half_width)) & (z <= (z0 + half_width))).astype(float)


def a_sideband(L, z, kappa0, f0, f, n_exp, z0, sigma, dBeta0, thetaB_rad, sign, window="gaussian"):
    if window == "gaussian":
        g = gaussian_window(z, z0, sigma)
    elif window == "tophat":
        g = tophat_window(z, z0, sigma)
    else:
        raise ValueError(f"Unknown window: {window}")

    kappa = kappa0 * (f0 / f) ** n_exp * g
    dBeta = sign * dBeta0 * np.cos(thetaB_rad)

    integrand = kappa * np.exp(1j * dBeta * z)
    a = np.trapezoid(integrand, z)
    return a


def power_law_slope(x, y):
    x = np.asarray(x)
    y = np.asarray(y)
    mask = (y > 0) & (x > 0)
    X = np.log10(x[mask])
    Y = np.log10(y[mask])
    if len(X) < 3:
        return np.nan, np.nan
    A = np.vstack([X, np.ones_like(X)]).T
    slope, intercept = np.linalg.lstsq(A, Y, rcond=None)[0]
    return slope, intercept


def main():
    p = argparse.ArgumentParser(description="Compact numerical check for SM (Δℓ=±1, scaling, asymmetry).")
    p.add_argument("--L", type=float, default=500e3, help="Path length in meters (default: 5e5 m)")
    p.add_argument("--points", type=int, default=20001, help="Number of z grid points (default: 20001)")
    p.add_argument("--z0-frac", type=float, default=0.6, help="Center of window as fraction of L (default: 0.6)")
    p.add_argument("--sigma-frac", type=float, default=0.1, help="Sigma as fraction of L (default: 0.1)")
    p.add_argument("--kappa0", type=float, default=2e-10, help="Coupling scale [1/m] (default: 2e-10)")
    p.add_argument("--f0", type=float, default=150e6, help="Reference frequency [Hz] for scaling (default: 150 MHz)")
    p.add_argument("--n-exp", type=float, default=1.5, help="Frequency exponent n (a ~ f^{-n}); default 1.5")
    p.add_argument("--dBeta0", type=float, default=2e-6, help="Phase-mismatch scale [1/m] (default: 2e-6)")
    p.add_argument("--thetaB-deg", type=float, default=40.0, help="B-field obliquity [deg] (default: 40)")
    p.add_argument("--freq-min", type=float, default=80e6, help="Min frequency [Hz] (default: 80 MHz)")
    p.add_argument("--freq-max", type=float, default=300e6, help="Max frequency [Hz] (default: 300 MHz)")
    p.add_argument("--freq-points", type=int, default=60, help="Number of frequencies (default: 60)")
    p.add_argument("--window", type=str, default="gaussian", choices=["gaussian", "tophat"], help="Longitudinal window")
    p.add_argument("--output-prefix", type=str, default="sm_check", help="Prefix for output files")
    p.add_argument("--make-plots", action="store_true", help="If set, save PNG plots for W_plus, W_minus, and asymmetry")
    p.add_argument("--thetaB-sweep", action="store_true", help="Print asymmetry for a small sweep of theta_B to demonstrate sign flip via cos(theta_B)")
    p.add_argument("--latex-table", action="store_true", help="Emit a LaTeX table (Table S1) with representative W_plus/W_minus values")
    p.add_argument("--table-freqs", type=str, default="90e6,150e6,220e6", help="Comma-separated list of frequencies (Hz) to include in the LaTeX table")
    
    args = p.parse_args()

    args.make_plots = True
    
    L = args.L
    z = np.linspace(0.0, L, args.points)
    z0 = args.z0_frac * L
    sigma = args.sigma_frac * L
    thetaB = np.deg2rad(args.thetaB_deg)

    freqs = np.linspace(args.freq_min, args.freq_max, args.freq_points)

    Wp = []
    Wm = []

    for f in freqs:
        ap = a_sideband(L, z, args.kappa0, args.f0, f, args.n_exp, z0, sigma, args.dBeta0, thetaB, +1, window=args.window)
        am = a_sideband(L, z, args.kappa0, args.f0, f, args.n_exp, z0, sigma, args.dBeta0, thetaB, -1, window=args.window)
        Wp.append(np.abs(ap) ** 2)
        Wm.append(np.abs(am) ** 2)

    Wp = np.array(Wp)
    Wm = np.array(Wm)
    asym = (Wp - Wm) / (Wp + Wm + 1e-300)  

    slope_p, _ = power_law_slope(freqs, Wp)
    slope_m, _ = power_law_slope(freqs, Wm)
    
    if args.thetaB_sweep:
        print("\nθ_B sweep demo (asymmetry at f = {:.1f} MHz):".format(args.f0/1e6))
        test_f = args.f0
        for th in [10, 20, 30, 40, 50, 60, 70]:
            th_rad = np.deg2rad(th)
            ap = a_sideband(args.L, z, args.kappa0, args.f0, test_f, args.n_exp,
                            z0, sigma, args.dBeta0, th_rad, +1, window=args.window)
            am = a_sideband(args.L, z, args.kappa0, args.f0, test_f, args.n_exp,
                            z0, sigma, args.dBeta0, th_rad, -1, window=args.window)
            wp, wm = (abs(ap)**2), (abs(am)**2)
            asym_demo = (wp - wm) / (wp + wm + 1e-300)
            print("  theta_B = {:>2d}°  ->  asym = {:+.3f}".format(th, asym_demo))
        print("")  # spacing
        
    # Write CSV
    out_csv = Path(f"{args.output_prefix}_results.csv")
    with out_csv.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["freq_Hz", "W_plus", "W_minus", "asymmetry"])
        for f, wp, wm, a in zip(freqs, Wp, Wm, asym):
            writer.writerow([f, wp, wm, a])

    print("Wrote:", out_csv)
    print(f"Estimated log-log slopes: slope_plus ≈ {slope_p:.3f}, slope_minus ≈ {slope_m:.3f}")
    print("Interpretation: W ~ f^s with s ≈ -2n in the ideal regime (here n = {:.2f} → expected s ≈ {:.1f})."
          .format(args.n_exp, -2*args.n_exp))


    if args.make_plots:
        # W_plus
        plt.figure()
        plt.loglog(freqs, Wp, marker='o', linestyle='-')
        plt.xlabel("Frequency [Hz]")
        plt.ylabel("W(+1)")
        plt.title("Sideband weight W(+1) vs frequency")
        plt.tight_layout()
        out1 = Path(f"{args.output_prefix}_Wplus_vs_freq.png")
        plt.savefig(out1, dpi=200)
        plt.close()

        # W_minus
        plt.figure()
        plt.loglog(freqs, Wm, marker='o', linestyle='-')
        plt.xlabel("Frequency [Hz]")
        plt.ylabel("W(-1)")
        plt.title("Sideband weight W(-1) vs frequency")
        plt.tight_layout()
        out2 = Path(f"{args.output_prefix}_Wminus_vs_freq.png")
        plt.savefig(out2, dpi=200)
        plt.close()

        # Asymmetry
        plt.figure()
        plt.plot(freqs, asym, marker='o', linestyle='-')
        plt.xlabel("Frequency [Hz]")
        plt.ylabel("Asymmetry (W+ - W-) / (W+ + W-)")
        plt.title("±ℓ asymmetry vs frequency")
        plt.tight_layout()
        out3 = Path(f"{args.output_prefix}_asymmetry_vs_freq.png")
        plt.savefig(out3, dpi=200)
        plt.close()

        print("Saved plots:", out1, out2, out3)


if __name__ == "__main__":
    main()
