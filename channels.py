   
import numpy as np

C = 299792458.0
F0 = 150e6
trap = np.trapezoid if hasattr(np, 'trapezoid') else np.trapz


def cumtrap(y, x):
    out = np.zeros_like(y)
    out[1:] = np.cumsum(0.5*(y[1:] + y[:-1])*np.diff(x))
    return out


def compute(csv, w=5.0e3, f=150e6):
    d = np.genfromtxt(csv, delimiter=',', names=True)
    k0 = 2*np.pi*f/C
    s = d['slant_distance_km']*1e3
    h = d['altitude_km']*1e3
    r = F0/f
    X, Y, dn = d['X']*r**2, d['Y']*r, d['delta_n_magnetoionic']*r**3
    grad_arch = d['grad_delta_n_per_m']*r**3
    kappa_arch = d['kappa_abs_per_m']*r**4
    kb = k0*np.sqrt(1 - X)
    R = {'f': f, 'w': w, 's': s}

                      
    R['int_dn'] = trap(dn, s)
    R['chi'] = k0*R['int_dn']
                                                       
    cosz = np.gradient(h, s)
    sinz = np.sqrt(np.clip(1 - cosz**2, 0, 1))
    R['zenith_deg'] = (np.degrees(np.arcsin(sinz[1:-1])).min(), np.degrees(np.arcsin(sinz[1:-1])).max())
    g_dn = np.gradient(dn, h)*sinz
    gX = np.gradient(X, h)*sinz
                                                                                                
    R['W_dn_same_bound'] = trap(kappa_arch, s)**2
    amp_per_grad = np.nanmedian(kappa_arch/np.where(grad_arch != 0, grad_arch, np.nan))
    R['W_dn_same_signed'] = (amp_per_grad*trap(g_dn, s))**2
    R['W_dn_cross3_bound'] = 1.5*R['W_dn_same_bound']
    R['W_dn_cross3_signed'] = 1.5*R['W_dn_same_signed']
    R['recon_ratio'] = trap(abs(g_dn), s)/trap(grad_arch, s)
                                                                           
    coef = np.sqrt(2)*dn/(kb*w**2)
    chis = k0*cumtrap(dn, s)
    R['a_conv'] = abs(trap(coef*np.exp(2j*chis), s))
    R['W_conv'] = R['a_conv']**2
    R['a_conv_nodetuning'] = trap(coef, s)
    R['W_conv_cap'] = 2/(k0*w)**4
                                                                   
    amp_iso = np.sqrt(2)/(4*kb*w)
    R['W_vec_bound'] = trap(amp_iso*abs(gX), s)**2
    R['W_vec_signed'] = trap(amp_iso*gX, s)**2
    for b in (1, -1):
        gb = -gX + 2*b*g_dn
        R[f'W_vec_bound_b{b:+d}'] = trap(amp_iso*abs(gb), s)**2
        R[f'W_vec_signed_b{b:+d}'] = trap(amp_iso*gb, s)**2
                                         
    cth = d['cos_theta_kB']
    tanth = np.sqrt(1 - cth**2)/cth
    R['d_walkoff'] = trap(dn*tanth, s)
    R['W_walkoff'] = R['d_walkoff']**2/(2*w**2)
                                                                              
    sr = (s[-1] - s)[::-1]
    g_mean = np.gradient(np.sqrt(1 - X), h)*sinz
    for label, g in (('common', g_mean), ('b+1', g_mean + g_dn), ('b-1', g_mean - g_dn)):
        gd = g[::-1]
        theta = trap(gd, sr)
        disp = trap(cumtrap(gd, sr), sr)
        a = 1j*k0*theta*w/(2*np.sqrt(2)) - disp/(np.sqrt(2)*w)
        R[f'scalar_{label}'] = dict(theta=theta, d=disp, W_tilt=(k0*theta*w)**2/8,
                                    W_disp=disp**2/(2*w**2), W=abs(a)**2)
    tp, tm = R['scalar_b+1']['theta'], R['scalar_b-1']['theta']
    dp, dm = R['scalar_b+1']['d'], R['scalar_b-1']['d']
    R['scalar_diff'] = dict(dtheta=tp - tm, dd=dp - dm,
                            W_other_axis=(k0*(tp - tm)*w)**2/8 + (dp - dm)**2/(2*w**2),
                            rel_W_diff=(R['scalar_b+1']['W'] - R['scalar_b-1']['W'])/(0.5*(R['scalar_b+1']['W'] + R['scalar_b-1']['W'])))
    return R
