   
import numpy as np
L = 1.0e6; z = np.linspace(0, L, 20001); f0 = 150e6
trap = np.trapezoid if hasattr(np, 'trapezoid') else np.trapz
g = np.exp(-((z - L/2)/(0.12*L))**2)                                                 
def amp(kappa, dbeta):
    Phi = np.concatenate([[0], np.cumsum(0.5*(dbeta[1:] + dbeta[:-1])*np.diff(z))])
    return -1j*trap(kappa*np.exp(1j*Phi), z)
k0 = 1e-9; db0 = 2.5e-5*np.ones_like(z)
                                                                   
for gam in (2, 3, 4):
    W = [abs(amp(k0*(f0/f)**gam*g, db0))**2 for f in (150e6, 300e6)]
    print(f"gamma={gam}: fitted exponent {np.log(W[1]/W[0])/np.log(2):.6f} (expected {-2*gam})")
                                                                                            
Wp = abs(amp(k0*g, db0))**2; Wm = abs(amp(k0*g, -db0))**2
print(f"symmetric conjugate integrands: (W+ - W-)/(W+ + W-) = {(Wp-Wm)/(Wp+Wm):.2e}")
                                                                        
z0 = np.zeros_like(z)
Wp = abs(amp(k0*np.ones_like(z), z0))**2; Wm = abs(amp(k0*np.exp(2j*np.pi*z/L), z0))**2
print(f"counterexample: W+ = {Wp:.4e} (|kappa0 L|^2 = {(k0*L)**2:.4e}), W- = {Wm:.2e}")
                                         
Wp = abs(amp(k0*g, db0))**2; Wm = abs(amp(0.5*np.exp(0.7j)*k0*g, db0))**2
print(f"unequal |kappa-| = |kappa+|/2 with a constant phase: W-/W+ = {Wm/Wp:.6f} (expected 0.25)")
                  
print(f"zero coupling: W = {abs(amp(0*g, db0))**2:.1e}")
                                                                                                
                                                                               
dz = z[1] - z[0]
for scale in (3e-8, 3e-6):
    kap = scale*g*np.exp(0.3j); a = np.array([1, 0], complex)
    def H(i): return np.array([[0, kap[i]], [np.conj(kap[i]), db0[i]]])
    for i in range(len(z) - 1):
        Hm = 0.5*(H(i) + H(i+1))
        f_ = lambda v, Hx: -1j*Hx@v
        k1 = f_(a, H(i)); k2 = f_(a + dz/2*k1, Hm); k3 = f_(a + dz/2*k2, Hm); k4 = f_(a + dz*k3, H(i+1))
        a = a + dz/6*(k1 + 2*k2 + 2*k3 + k4)
    W1 = abs(amp(np.conj(kap), db0))**2
    print(f"two-mode Hermitian test, coupling scale {scale:.0e}: |a0|^2+|a1|^2-1 = {abs(a[0])**2+abs(a[1])**2-1:.1e}, "
          f"|a1|^2 = {abs(a[1])**2:.4e}, first-order {W1:.4e}, ratio {abs(a[1])**2/W1:.4f}")
