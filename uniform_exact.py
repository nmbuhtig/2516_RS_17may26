                                                                             
                                                                               
                                                                           
                               
import numpy as np, sys
c=299792458.0
f=150e6; k0=2*np.pi*f/c
X=1.26e-3; Y=8.9e-3
w=5000.0
thetaB=float(sys.argv[1]) if len(sys.argv)>1 else 0.0                            
L=float(sys.argv[2]) if len(sys.argv)>2 else 5e5
N=256; ext=10*w
x=(np.arange(N)-N/2)*ext/N; Xg,Yg=np.meshgrid(x,x,indexing='ij')
kx=2*np.pi*np.fft.fftfreq(N,ext/N); KX,KY=np.meshgrid(kx,kx,indexing='ij')
                                                
th=np.radians(thetaB); bh=np.array([np.sin(th),0,np.cos(th)])
S=1-X/(1-Y**2); D=-X*Y/(1-Y**2); P=1-X
                                                                                 
I=np.eye(3); bb=np.outer(bh,bh)
cross=np.array([[0,-bh[2],bh[1]],[bh[2],0,-bh[0]],[-bh[1],bh[0],0]])
eps=S*(I-bb)+P*bb + 1j*D*cross
def modes(kxv,kyv):
                                                                      
                                                          
    sols=[];vecs=[]
    for kxi,kyi in zip(kxv,kyv):
                                                              
        A2=np.array([[ -1,0,0],[0,-1,0],[0,0,0]],complex)
        A1=np.array([[0,0,kxi],[0,0,kyi],[kxi,kyi,0]],complex)
        kp2=kxi**2+kyi**2
        A0=np.array([[kxi*kxi-kp2,kxi*kyi,0],[kxi*kyi,kyi*kyi-kp2,0],[0,0,-kp2]],complex)+k0**2*eps
                                                                        
        zs=k0*np.array([0.9,0.95,1.0,1.05,1.1])
        dets=[np.linalg.det(A2*z*z+A1*z+A0) for z in zs]
        p=np.polyfit(zs/k0,dets,4); r=np.roots(p)*k0
        r=r[np.abs(r.imag)<1e-9*k0]; r=np.sort(r.real[r.real>0])[-2:]
                                   
        out=[];ev=[]
        for z in r:
            for _ in range(30):
                M=A2*z*z+A1*z+A0; d=np.linalg.det(M)
                h=1e-6; d2=np.linalg.det(A2*(z+h)**2+A1*(z+h)+A0)
                z=z-d/((d2-d)/h)
            M=A2*z*z+A1*z+A0
            u,s,vh=np.linalg.svd(M); v=vh.conj()[-1]
            out.append(z.real); ev.append(v)
        sols.append(out); vecs.append(ev)
    return np.array(sols),np.array(vecs)
u0=np.sqrt(2/np.pi)/w*np.exp(-(Xg**2+Yg**2)/w**2)
r=np.hypot(Xg,Yg); phi=np.arctan2(Yg,Xg)
ep=np.array([1,-1j,0])/np.sqrt(2); em=np.array([1,1j,0])/np.sqrt(2)
A=np.fft.fft2(u0)
                           
mask=np.abs(A)>np.abs(A).max()*1e-14
idx=np.argwhere(mask)
kz,V=modes(KX[mask],KY[mask])
Ein=np.outer(np.ones(len(idx)),ep)*A[mask][:,None]                             
Eout=np.zeros((len(idx),3),complex)
kref=np.mean(kz[np.argmin(KX[mask]**2+KY[mask]**2)])
for i in range(len(idx)):
    T=np.array([V[i,0][:2],V[i,1][:2]]).T                        
    cc=np.linalg.solve(T,Ein[i,:2])
    for m in range(2):
        Eout[i]+=cc[m]*V[i,m]*np.exp(1j*(kz[i,m]-kref)*L)
Ex=np.zeros((N,N),complex);Ey=np.zeros((N,N),complex)
Ex[mask]=Eout[:,0];Ey[mask]=Eout[:,1]
Ex=np.fft.ifft2(Ex);Ey=np.fft.ifft2(Ey)
Ep=(Ex+1j*Ey)/np.sqrt(2); Em=(Ex-1j*Ey)/np.sqrt(2)                                    
dA=(ext/N)**2
u1=np.sqrt(2)*r/w*u0; u2=np.sqrt(2)*r**2/w**2*u0
def proj(F,U,l): return np.sum(np.conj(U*np.exp(1j*l*phi))*F)*dA
print("thetaB=%.1f L=%.0f"%(thetaB,L))
print(" |a(+,0)|=%.6f"%abs(proj(Ep,u0,0)))
for l in (-2,-1,1,2):
    print(" |a(+,%+d)|=%.3e  |a(-,%+d)|=%.3e"%(l,abs(proj(Ep,[u1,u2][abs(l)-1],l)),l,abs(proj(Em,[u1,u2][abs(l)-1],l))))
dn=X*Y*np.cos(th)/2; kbar=k0*np.sqrt(1-X)
Phi=2*k0*dn*L
print(" predicted |a(-,-2)| (theta=0 formula) = %.3e"%(np.sqrt(2)*abs(np.exp(1j*Phi)-1)/(2*kbar*k0*w**2)))
print(" predicted walk-off-type |a(+-1)| ~ %.3e"%(0.5*X*Y*np.sin(th)*np.sqrt(2)/w*L/2))
