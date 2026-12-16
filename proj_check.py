                                                                                     
import sympy as sp
x,y,k=sp.symbols('x y k',real=True)
f=sp.Function('f')(x,y); Ep=sp.Function('Ep')(x,y); Em=sp.Function('Em')(x,y)
e=lambda b: sp.Matrix([1,-sp.I*b])/sp.sqrt(2)
E=Ep*e(1)+Em*e(-1)
gradf=sp.Matrix([f.diff(x),f.diff(y)])
s=(gradf.T*E)[0]
T=sp.Matrix([s.diff(x),s.diff(y)])/(2*k)
D=lambda b,u: u.diff(x)+sp.I*b*u.diff(y)
for c in (1,-1):
    proj=(e(c).conjugate().T*T)[0]
    pred=sum(D(c,(D(-b,f))*Eb) for b,Eb in ((1,Ep),(-1,Em)))/(4*k)
    print("branch",c,"difference ->",sp.simplify(sp.expand(proj-pred)))

                                   

x,y,k=sp.symbols('x y k',real=True)
P=sp.Function('P')(x,y); ep=sp.Function('epp')(x,y); em=sp.Function('epm')(x,y)
Ep=sp.Function('Ep')(x,y); Em=sp.Function('Em')(x,y)
e=lambda b: sp.Matrix([1,-sp.I*b])/sp.sqrt(2)
E=Ep*e(1)+Em*e(-1); DE=ep*Ep*e(1)+em*Em*e(-1)
div=lambda V: V[0].diff(x)+V[1].diff(y)
Q=div(E)-div(DE)/P
T=-sp.Matrix([Q.diff(x),Q.diff(y)])/(2*k)
D=lambda b,u: u.diff(x)+sp.I*b*u.diff(y)
for c in (1,-1):
    proj=(e(c).conjugate().T*T)[0]
    pred=-sum(D(c, D(-b,Eb) - D(-b,eb*Eb)/P) for b,Eb,eb in ((1,Ep,ep),(-1,Em,em)))/(4*k)
    print("branch",c,"difference ->",sp.simplify(sp.expand(proj-pred)))
