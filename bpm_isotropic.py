                                                                                   
                                                                           
                                                                               
                                                                                              
import numpy as np, sys
k=1.0; w=100.0; g=2e-4; Z=500.0; nz=2000
withV = len(sys.argv)>1 and sys.argv[1]=='V'
N=256; ext=10*w; dx=ext/N
x=(np.arange(N)-N/2)*dx; X,Y=np.meshgrid(x,x,indexing='ij')
kk=2*np.pi*np.fft.fftfreq(N,dx); KX,KY=np.meshgrid(kk,kk,indexing='ij')
r=np.hypot(X,Y); ph=np.arctan2(Y,X)
u0=np.sqrt(2/np.pi)/w*np.exp(-r**2/w**2); u1=np.sqrt(2)*r/w*u0
Ep=u0.astype(complex); Em=np.zeros_like(Ep)
dz=Z/nz
V=(k/2)*g*X if withV else 0*X                                             
diff=np.exp(-1j*(KX**2+KY**2)/(2*k)*dz)
Dp=1j*KX - KY                                     
Dm=1j*KX + KY                                     
def vec(Ep,Em):
    S=np.fft.fft2(Ep+Em)
    return (g/(4*k))*np.fft.ifft2(Dp*S), (g/(4*k))*np.fft.ifft2(Dm*S)
P0=np.sum(abs(Ep)**2+abs(Em)**2)*dx*dx
for n in range(nz):
                                                                   
    Ep=np.exp(1j*V*dz/2)*Ep; Em=np.exp(1j*V*dz/2)*Em
    def rhs(a,b):
        vp,vm=vec(a,b); return 1j*vp, 1j*vm
    k1=rhs(Ep,Em); k2=rhs(Ep+dz*k1[0],Em+dz*k1[1])
    Ep=Ep+dz/2*(k1[0]+k2[0]); Em=Em+dz/2*(k1[1]+k2[1])
    Ep=np.exp(1j*V*dz/2)*Ep; Em=np.exp(1j*V*dz/2)*Em
    Ep=np.fft.ifft2(diff*np.fft.fft2(Ep)); Em=np.fft.ifft2(diff*np.fft.fft2(Em))
                                                                                   
bk=np.exp(+1j*(KX**2+KY**2)/(2*k)*Z)
Epr=np.fft.ifft2(bk*np.fft.fft2(Ep)); Emr=np.fft.ifft2(bk*np.fft.fft2(Em))
proj=lambda F,U,l: np.sum(np.conj(U*np.exp(1j*l*ph))*F)*dx*dx
P1=np.sum(abs(Ep)**2+abs(Em)**2)*dx*dx
pred=(g/(4*k))*np.sqrt(2)/w*Z
print("V on" if withV else "V off")
print(" power change (int|E|^2): %.3e"%(P1/P0-1))
print(" |a(+,+1)|=%.4e |a(+,-1)|=%.4e |a(-,-1)|=%.4e |a(-,+1)|=%.4e"%tuple(abs(proj(F,u1,l)) for F,l in ((Epr,1),(Epr,-1),(Emr,-1),(Emr,1))))
print(" first-order prediction for (+,+1) and (-,-1): %.4e"%pred)
Ip=abs(Ep)**2; yc=np.sum(Y*Ip)/np.sum(Ip); xc=np.sum(X*Ip)/np.sum(Ip)
print(" E+ centroid: x=%.4f y=%.4f ; predicted y drift b g Z/(4k)=%.4f ; x refraction g Z^2/4=%.3f"%(xc,yc,g*Z/(4*k),g*Z**2/4))
                                                                                        
Ex=(Ep+Em)/np.sqrt(2); Ey=1j*(Ep-Em)/np.sqrt(2)
Ez=(1j/k)*np.fft.ifft2(1j*KX*np.fft.fft2(Ex)+1j*KY*np.fft.fft2(Ey))
It=abs(Ex)**2+abs(Ey)**2+abs(Ez)**2
print(" total |E|^2 centroid y=%.4f ; power change incl. Ez: %.3e"%(np.sum(Y*It)/np.sum(It), np.sum(It)*dx*dx/P0-1))
