   
import sys
from channels import compute

csv = sys.argv[1]
w = float(sys.argv[2]) if len(sys.argv) > 2 else 5.0e3
f = float(sys.argv[3]) if len(sys.argv) > 3 else 150e6
R = compute(csv, w, f)
print(f"f = {f/1e6:.1f} MHz, w = {w/1e3:.2f} km, path = {R['s'][0]/1e3:.1f}-{R['s'][-1]/1e3:.1f} km slant")
print(f"zenith angle along ray: {R['zenith_deg'][0]:.1f}-{R['zenith_deg'][1]:.1f} deg")
print(f"int dn ds = {R['int_dn']:.4f} m ; Faraday chi = {R['chi']:.3f} rad")
print(f"dn gradient, same branch dl=-b: W bound = {R['W_dn_same_bound']:.3e}, signed = {R['W_dn_same_signed']:.3e}")
print(f"  vertical reconstruction / archived gradient (integral) = {R['recon_ratio']:.3f}")
print(f"dn gradient, cross branch dl=-3b: W bound = {R['W_dn_cross3_bound']:.3e}, signed = {R['W_dn_cross3_signed']:.3e} (detuning omitted)")
print(f"uniform conversion dl=-2b: |a| = {R['a_conv']:.3e}, W = {R['W_conv']:.3e} "
      f"(no detuning |a| = {R['a_conv_nodetuning']:.3e}; cap 2/(kw)^4 = {R['W_conv_cap']:.3e})")
print(f"vector gradient (B0-independent): W bound = {R['W_vec_bound']:.3e}, signed = {R['W_vec_signed']:.3e}")
for b in ('+1', '-1'):
    print(f"  branch b={b}: W bound = {R['W_vec_bound_b'+b]:.4e}, signed = {R['W_vec_signed_b'+b]:.4e}")
print(f"walk-off: displacement = {R['d_walkoff']:.3e} m per branch, W(+-1) = {R['W_walkoff']:.3e}")
print("scalar phase-potential baseline (entrance at top, exit at bottom):")
for lab in ('common', 'b+1', 'b-1'):
    q = R['scalar_' + lab]
    print(f"  {lab}: tilt {q['theta']:+.3e} rad, displacement {q['d']:+.2f} m, "
          f"W tilt {q['W_tilt']:.2e} + displacement {q['W_disp']:.2e} = {q['W']:.3e}")
q = R['scalar_diff']
print(f"  branch difference: tilt {q['dtheta']:+.3e} rad, displacement {q['dd']:+.3f} m, "
      f"relative W difference {q['rel_W_diff']:+.1%}, one branch about the other's axis W = {q['W_other_axis']:.1e}")
