                                                                                    
                                                                                                    
import numpy as np, sys
k0=1.0; X0=0.05; Y=0.2; gX=float(sys.argv[2]) if len(sys.argv)>2 else 4e-4
w=100.0; Z=300.0; nz=1200; inp=int(sys.argv[1])                   
N=256; dx=10*w/N
x=(np.arange(N)-N/2)*dx; X,Yg=np.meshgrid(x,x,indexing='ij')
kk=2*np.pi*np.fft.fftfreq(N,dx); KX,KY=np.meshgrid(kk,kk,indexing='ij')
r=np.hypot(X,Yg); ph=np.arctan2(Yg,X)
Xp=X0+gX*X; P=1-Xp
eps={b:1-Xp/(1+b*Y) for b in (1,-1)}
nb={b:np.sqrt(1-X0/(1+b*Y)) for b in (1,-1)}
nbar0=(nb[1]+nb[-1])/2; kb=k0*nbar0
V={b:k0*(nb[b]-nbar0) for b in (1,-1)}                                                  
D=lambda c,F: np.fft.ifft2((1j*KX - c*KY)*np.fft.fft2(F))                      
u0=np.sqrt(2/np.pi)/w*np.exp(-r**2/w**2)
E={1:np.zeros((N,N),complex),-1:np.zeros((N,N),complex)}; E[inp]=u0.astype(complex)
dz=Z/nz; diff=np.exp(-1j*(KX**2+KY**2)/(2*kb)*dz)
def rhs(E):
    S=sum(D(-b,E[b]) - D(-b,eps[b]*E[b])/P for b in (1,-1))
    return {c: 1j*(V[c]*E[c] - D(c,S)/(4*kb)) for c in (1,-1)}
for n in range(nz):
    k1=rhs(E); Et={c:E[c]+dz*k1[c] for c in E}; k2=rhs(Et)
    E={c:E[c]+dz/2*(k1[c]+k2[c]) for c in E}
    E={c:np.fft.ifft2(diff*np.fft.fft2(E[c])) for c in E}
bk=np.exp(+1j*(KX**2+KY**2)/(2*kb)*Z)
Er={c:np.fft.ifft2(bk*np.fft.fft2(E[c])) for c in E}
def lg(l): return np.sqrt(2/(np.pi*__import__("math").factorial(abs(l))))/w*(np.sqrt(2)*r/w)**abs(l)*np.exp(-r**2/w**2)*np.exp(1j*l*ph)
proj=lambda F,l: np.sum(np.conj(lg(l))*F)*dx*dx
b=inp
same_pred=(1/(4*kb))*abs(gX/(1+b*Y))/(1-X0)*np.sqrt(2)/w*Z
cross_coef=(1/(4*kb))*abs(1-(1-X0/(1+b*Y))/(1-X0))*2*np.sqrt(2)/w**2
dbeta=V[-b]-V[b]; cross_pred=cross_coef*abs(2*np.sin(dbeta*Z/2)/dbeta)
print(f"input b={b:+d}: same(l={b:+d}) |a|={abs(proj(Er[b],b)):.4e} pred {same_pred:.4e}; same(l={-b:+d}) {abs(proj(Er[b],-b)):.2e}")
print(f"   cross(l={-2*b:+d}) |a|={abs(proj(Er[-b],-2*b)):.4e} pred(uniform) {cross_pred:.4e}; cross(l={-b:+d}) {abs(proj(Er[-b],-b)):.3e}")
