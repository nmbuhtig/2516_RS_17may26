   
import sys, os, datetime
import numpy as np
import PyIRI, PyIRI.main_library as ml
import ppigrf

LAT0, LON0 = 52.915, 6.869
ELEV, AZ = np.radians(60.13), np.radians(191.86)
YEAR, MTH, DAY, UT = 2020, 6, 21, 12.0
F107 = 73.0
F = 150e6
DATE = datetime.datetime(2020, 6, 21, 12, 0)
A, E2 = 6378.137, 6.69437999014e-3                                  
e = 1.602176634e-19; me = 9.1093837015e-31; eps0 = 8.8541878128e-12

def geod2ecef(lat, lon, h):
    la, lo = np.radians(lat), np.radians(lon)
    N = A/np.sqrt(1 - E2*np.sin(la)**2)
    return np.array([(N + h)*np.cos(la)*np.cos(lo), (N + h)*np.cos(la)*np.sin(lo), (N*(1 - E2) + h)*np.sin(la)])

def ecef2geod(p):
    x, y, z = p
    lon = np.arctan2(y, x); r = np.hypot(x, y)
    lat = np.arctan2(z, r*(1 - E2))
    for _ in range(8):
        N = A/np.sqrt(1 - E2*np.sin(lat)**2)
        h = r/np.cos(lat) - N
        lat = np.arctan2(z, r*(1 - E2*N/(N + h)))
    return np.degrees(lat), np.degrees(lon), h

def enu_basis(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    east = np.array([-np.sin(lo), np.cos(lo), 0.0])
    north = np.array([-np.sin(la)*np.cos(lo), -np.sin(la)*np.sin(lo), np.cos(la)])
    up = np.array([np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)])
    return east, north, up

p0 = geod2ecef(LAT0, LON0, 0.0)
E0, N0, U0 = enu_basis(LAT0, LON0)
u = np.cos(ELEV)*np.sin(AZ)*E0 + np.cos(ELEV)*np.cos(AZ)*N0 + np.sin(ELEV)*U0                   
k_hat = -u                                                                                                
t1 = np.cross(u, U0); t1 /= np.linalg.norm(t1); t2 = np.cross(u, t1)

def slant_for_alt(hk):
    lo, hi = 0.0, 3*hk + 10
    for _ in range(60):
        mid = 0.5*(lo + hi)
        if ecef2geod(p0 + mid*u)[2] < hk: lo = mid
        else: hi = mid
    return 0.5*(lo + hi)

STEP = float(os.environ.get('STEP_KM', '10'))
alts = np.arange(80.0, 1000.0 + 0.1*STEP, STEP)
s = np.array([slant_for_alt(a) for a in alts])
coeff_dir = os.path.join(os.path.dirname(PyIRI.__file__), 'coefficients')
aalt = np.arange(50.0, 1101.0, 0.5)

def fields(points):
    geo = np.array([ecef2geod(p) for p in points])
    lat, lon, hh = geo[:, 0], geo[:, 1], geo[:, 2]
    out = ml.IRI_density_1day(YEAR, MTH, DAY, np.array([UT]), lon, lat, aalt, F107, coeff_dir, 0)
    edp = out[-1][0]                                                       
    Ne = np.array([np.interp(hh[i], aalt, edp[:, i]) for i in range(len(hh))])
    Be, Bn, Bu = ppigrf.igrf(lon, lat, hh, DATE)
    Be, Bn, Bu = np.ravel(Be)*1e-9, np.ravel(Bn)*1e-9, np.ravel(Bu)*1e-9
    Bmag = np.sqrt(Be**2 + Bn**2 + Bu**2)
    cos_t = np.empty(len(hh))
    for i in range(len(hh)):
        Ei, Ni, Ui = enu_basis(lat[i], lon[i])
        Bvec = Be[i]*Ei + Bn[i]*Ni + Bu[i]*Ui
        cos_t[i] = np.dot(k_hat, Bvec)/Bmag[i]
    w = 2*np.pi*F
    X = Ne*e**2/(eps0*me*w**2); Y = e*Bmag/(me*w)
    return dict(lat=lat, lon=lon, h=hh, Ne=Ne, B=Bmag, cos=cos_t, X=X, Y=Y, dn=0.5*X*Y*cos_t)

def profile(h_km):
    c = fields([p0 + si*u for si in s])
    g = []
    for t in (t1, t2):
        fp = fields([p0 + si*u + 0.5*h_km*t for si in s])
        fm = fields([p0 + si*u - 0.5*h_km*t for si in s])
        g.append((fp['dn'] - fm['dn'])/(h_km*1e3))
    grad = np.hypot(*g)
    nbar = np.sqrt(1 - c['X']); k0 = 2*np.pi*F/299792458.0
    kappa = grad/(np.sqrt(2)*nbar*k0*5e3)
    return c, grad, kappa

if __name__ == '__main__':
    hs = [float(a) for a in sys.argv[1:]] or [5.0]
    for hk in hs:
        c, grad, kappa = profile(hk)
        fn = f'regenerated_profile_h{hk:g}_step{STEP:g}.csv'
        with open(fn, 'w') as fp:
            fp.write('altitude_km,slant_distance_km,Ne_m3,B_microtesla,cos_theta_kB,X,Y,delta_n_magnetoionic,'
                     'grad_delta_n_per_m,kappa_abs_per_m\n')
            for i in range(len(alts)):
                fp.write(f"{alts[i]:g},{s[i]:.10e},{c['Ne'][i]:.10e},{c['B'][i]*1e6:.10e},{c['cos'][i]:.10e},{c['X'][i]:.10e},"
                         f"{c['Y'][i]:.10e},{c['dn'][i]:.10e},{grad[i]:.10e},{kappa[i]:.10e}\n")
        print('wrote', fn)
