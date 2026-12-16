   
import sys, numpy as np
from scipy.integrate import simpson

a = np.genfromtxt(sys.argv[1], delimiter=',', names=True)
s = a['slant_distance_km']*1e3; k = a['kappa_abs_per_m']
W = np.trapezoid(k, s)**2
print(f'archived W0 (trapezoid, 10 km)   = {W:.4e}')
print(f'Simpson / trapezoid               = {simpson(k, x=s)**2/W:.3f}')
print(f'20-km subsample / 10-km           = {np.trapezoid(k[::2], s[::2])**2/W:.3f}')
if len(sys.argv) > 2:
    r = np.genfromtxt(sys.argv[2], delimiter=',', names=True)
    for c in ('slant_distance_km', 'B_microtesla', 'cos_theta_kB', 'Ne_m3'):
        rel = np.abs(r[c]/a[c] - 1)
        print(f'{c:18s} max |rel. diff| = {rel.max():.2e}')
    rel = r['Ne_m3']/a['Ne_m3']
    for h, q in zip(a['altitude_km'], rel):
        if abs(q - 1) > 1e-3:
            print(f'  Ne differs at {h:6.0f} km: regenerated/archived = {q:.3f}')
    q = r['grad_delta_n_per_m']/a['grad_delta_n_per_m']
    for h, g in zip(a['altitude_km'], q):
        if abs(g - 1) > 1e-2:
            print(f'  |grad dn| differs at {h:6.0f} km: regenerated/archived = {g:.3f}')
    print(f'regenerated W0 = {np.trapezoid(r["kappa_abs_per_m"], r["slant_distance_km"]*1e3)**2:.4e}')
