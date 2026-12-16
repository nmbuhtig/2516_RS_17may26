                                                                                       
                                                                                            
import numpy as np, math
                                                                                    
                                                                                                    

k0=1.0; X0=0.05; Y=0.2; gX=4e-4
w=100.0; Z=300.0; nz=1200;                    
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

def lg(l): return np.sqrt(2/(np.pi*math.factorial(abs(l))))/w*(np.sqrt(2)*r/w)**abs(l)*np.exp(-r**2/w**2)*np.exp(1j*l*ph)
for b in (1,-1):
    E={b:u0.astype(complex), -b:np.zeros((N,N),complex)}
    S=sum(D(-bb,E[bb]) - D(-bb,eps[bb]*E[bb])/P for bb in (1,-1))
    T={c:-D(c,S)/(4*kb) for c in (1,-1)}
    pr=lambda F,l: np.sum(np.conj(lg(l))*F)*dx*dx
    print(f"b={b:+d}: <same,{b:+d}>={abs(pr(T[b],b)):.4e} <same,{-b:+d}>={abs(pr(T[b],-b)):.4e} <cross,{-b:+d}>={abs(pr(T[-b],-b)):.4e} <cross,{-2*b:+d}>={abs(pr(T[-b],-2*b)):.4e}")
    print("   dbeta*Z =", (V[-b]-V[b])*Z)

                  
k0=1.0; X0=0.05; Y0=0.2; gY=2e-3; w=100.0; N=256; dx=10*w/N
x=(np.arange(N)-N/2)*dx; X,Yg=np.meshgrid(x,x,indexing='ij')
kk=2*np.pi*np.fft.fftfreq(N,dx); KX,KY=np.meshgrid(kk,kk,indexing='ij')
r=np.hypot(X,Yg); ph=np.arctan2(Yg,X)
Yx=Y0+gY*X; P=1-X0+0*X
eps={b:1-X0/(1+b*Yx) for b in (1,-1)}
nbar0=(np.sqrt(1-X0/(1+Y0))+np.sqrt(1-X0/(1-Y0)))/2; kb=k0*nbar0
D=lambda c,F: np.fft.ifft2((1j*KX - c*KY)*np.fft.fft2(F))
u0=np.sqrt(2/np.pi)/w*np.exp(-r**2/w**2)
def lg(l): return np.sqrt(2/(np.pi*math.factorial(abs(l))))/w*(np.sqrt(2)*r/w)**abs(l)*np.exp(-r**2/w**2)*np.exp(1j*l*ph)
pr=lambda F,l: np.sum(np.conj(lg(l))*F)*dx*dx
for b in (1,-1):
    E={b:u0.astype(complex), -b:np.zeros((N,N),complex)}
    S=sum(D(-bb,E[bb]) - D(-bb,eps[bb]*E[bb])/P for bb in (1,-1))
    T={c:-D(c,S)/(4*kb) for c in (1,-1)}
    grad=X0*gY/(1+b*Y0)**2/(1-X0); pred=grad/(4*kb)*np.sqrt(2)/w
    print(f"b={b:+d}: same(+b)={abs(pr(T[b],b)):.4e} same(-b)={abs(pr(T[b],-b)):.4e} cross(-b)={abs(pr(T[-b],-b)):.4e} pred={pred:.4e}")

                                                                                                      
exec(open(__file__).read().split('# ---- Part 2 ----')[0].split('for b in (1,-1):')[0])
for b in (1,-1):
    E={b:u0.astype(complex), -b:np.zeros((N,N),complex)}
    S=sum(D(-bb,E[bb]) - D(-bb,eps[bb]*E[bb])/P for bb in (1,-1))
    T={c:-D(c,S)/(4*kb) for c in (1,-1)}
    pr=lambda F,l: np.sum(np.conj(lg(l))*F)*dx*dx
    print(f"b={b:+d} same:", {l:f"{abs(pr(T[b],l)):.2e}" for l in range(-3,4)})
    print(f"b={b:+d} cross:", {l:f"{abs(pr(T[-b],l)):.2e}" for l in range(-4,4)})
