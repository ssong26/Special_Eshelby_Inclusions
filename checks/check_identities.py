
"""Floating-point checks of identities used in the paper. Not part of the proofs."""
import numpy as np, sympy as sp
def near(a,b,tol=1e-11):
    if not abs(a-b)<=tol*max(1,abs(a),abs(b)): raise ValueError((a,b))
    return a,b
from math import factorial
kap = 0.37
def quad(nz=60, nphi=120):
    z,w = np.polynomial.legendre.leggauss(nz)
    ph = 2*np.pi*np.arange(nphi)/nphi
    Z,P = np.meshgrid(z,ph,indexing='ij'); S=np.sqrt(1-Z**2)
    U = np.stack([S*np.cos(P),S*np.sin(P),Z],-1).reshape(-1,3)
    return U, (w[:,None]*np.ones(nphi)*2*np.pi/nphi).ravel()
U,W = quad()
X = sp.symbols('x y z', real=True); x,y,z = X
r = sp.sqrt(x**2+y**2+z**2)
K = ((2*sp.Float(kap)+1)/r - z**2/r**3)/(8*sp.pi)
lam = lambda e: sp.lambdify(X, e, 'numpy')
g = (kap+U[:,2]**2)/(8*np.pi**2)
# 1. plane formula in the unit ball against direct integration
p0 = np.array([.3,-.2,.45]); ux = U@p0
R = -ux+np.sqrt(ux**2+1-p0@p0)
print('1 plane formula', *near((W*lam(K)(*U.T)*R**2/2).sum(), (W*g*np.pi*(1-ux**2)).sum()))
# 2. ray moments vanish for a tilted ellipsoid seen from a point off its centre
A = np.array([[1.3,.2,.5],[.2,.8,-.3],[.5,-.3,1.1]]); l = np.array([.3,-.2,.25])
q = np.einsum('ij,jk,ik->i',U,A,U); ll = U@l
p = (ll+np.sqrt(ll**2+4*q))/2
mx = 0
for n in range(3,7):
    for (i,j,k) in [(n,0,0),(n-1,0,1),(1,1,n-2),(0,2,n-2)]:
        D = lam(sp.diff(K,*[v for v,c in zip(X,(i,j,k)) if c for v in [(v,c)]]))(*U.T)
        mx = float(np.maximum(mx, abs((W*D*p**(n-2)).sum())/(W*abs(D)*p**(n-2)).sum()))
print('2 largest relative moment, ellipsoid, n=3..6:', mx)
if not (np.isfinite(mx) and mx<1e-13): raise ValueError(mx)
# 3. Theorem on fibres, stage m=4: value predicted for D = quadratic + eps*|y|^2 cos(4 phi)
a=1.1; B=np.array([.5,-.3]); L=np.array([.35,.2]); eps=.07
t,wt = np.polynomial.legendre.leggauss(400); t2=t/np.sqrt(1-t**2)*1.0; wt2=wt/(1-t**2)**1.5
ph=2*np.pi*np.arange(64)/64; v=np.stack([np.cos(ph),np.sin(ph)])
Dv=1.3*v[0]**2+.8*v[1]**2+.4*v[0]*v[1]+eps*np.cos(4*ph)
Bv=B@v; Lv=L@v; beta=(np.exp(-1j*ph)*Bv).mean(); la=(np.exp(-1j*ph)*Lv).mean()
T=sp.symbols('t'); m=4
km=(-1)**m*sp.factorial2(2*m-1)/(4*sp.pi)*(sp.Float(kap)*(1+T**2)**(-m-sp.Rational(1,2))+sp.diff(T*(1+T**2)**(-m-sp.Rational(1,2)),T)/2)
I0=(wt2*sp.lambdify(T,km,'numpy')(t2)).sum(); Zs=sp.symbols('Z')
for j in range(4):
    N=m+j-2; kj=sp.lambdify(T,sp.diff(km,T,j),'numpy')(t2)
    qq=a*t2[:,None]**2+t2[:,None]*Bv+Dv; d=np.sqrt(Lv**2+4*qq)
    SN=(((Lv+d)/2)**N+((Lv-d)/2)**N)/N
    num=((wt2*kj)@SN*np.exp(1j*m*ph)).mean()
    ser=sp.series((1-a*Zs**2)**-1,Zs,0,6).removeO()   # m=4, l=1: (lambda+beta Z)^0 (1-aZ^2)^(-1)
    X1=(np.exp(4j*ph)*Dv).mean()
    print('3 j=%d'%j, *near(num, complex((-1)**j*factorial(j)*I0*X1*float(sp.Poly(ser,Zs).coeff_monomial(Zs**j)))))
# stage m=6, l=1,2 (D has frequencies 0, 2 and 8, so that stages 4 and 5 hold)
m=6; Dv=1.3*v[0]**2+.8*v[1]**2+.4*v[0]*v[1]+eps*np.cos(8*ph)
km=(-1)**m*sp.factorial2(2*m-1)/(4*sp.pi)*(sp.Float(kap)*(1+T**2)**(-m-sp.Rational(1,2))+sp.diff(T*(1+T**2)**(-m-sp.Rational(1,2)),T)/2)
I0=(wt2*sp.lambdify(T,km,'numpy')(t2)).sum()
for j in range(4):
    N=m+j-2; kj=sp.lambdify(T,sp.diff(km,T,j),'numpy')(t2)
    qq=a*t2[:,None]**2+t2[:,None]*Bv+Dv; d=np.sqrt(Lv**2+4*qq)
    SN=(((Lv+d)/2)**N+((Lv-d)/2)**N)/N
    num=((wt2*kj)@SN*np.exp(1j*m*ph)).mean(); pred=0
    for l in (1,2):
        Mp=m-2-2*l; Xl=(np.exp(1j*(2*m-2-2*l)*ph)*Dv**l).mean()
        Zc=np.exp(2j*np.pi*np.arange(64)/64)*.3
        F=(la+beta*Zc)**Mp*(1-a*Zc**2)**(-(l+Mp)); cj=(F*Zc**(-j)).mean()
        pred+=Xl*factorial(l+Mp-1)/factorial(l)/factorial(Mp)*cj
    print('3 m=6 j=%d'%j, *near(num, (-1)**j*factorial(j)*I0*pred))
# c = 0: stage m=7, l=1 (D has frequencies 0, 2, 8) and stage m=8, l=2 (frequencies 0, 2, 4)
for m,l,f in ((7,1,8),(8,2,4)):
    Dv=1.3*v[0]**2+.8*v[1]**2+.4*v[0]*v[1]+eps*np.cos(f*ph)
    km=(-1)**m*sp.factorial2(2*m-1)/(4*sp.pi)*sp.diff(T*(1+T**2)**(-m-sp.Rational(1,2)),T)/2
    I1=(wt2*t2**2*sp.lambdify(T,km,'numpy')(t2)).sum(); Mp=m-4-2*l; Xl=(np.exp(1j*(2*m-4-2*l)*ph)*Dv**l).mean()
    for j in range(4):
        N=m+j-2; kj=sp.lambdify(T,sp.diff(km,T,j),'numpy')(t2)
        qq=a*t2[:,None]**2+t2[:,None]*Bv+Dv; d=np.sqrt(Lv**2+4*qq)
        SN=(((Lv+d)/2)**N+((Lv-d)/2)**N)/N
        num=((wt2*kj)@SN*np.exp(1j*m*ph)).mean(); size=(abs(wt2*kj)@abs(SN)).mean()
        Zc=np.exp(2j*np.pi*np.arange(64)/64)*.3
        cj=((la+beta*Zc)**Mp*(1-a*Zc**2)**(-(l+Mp))*Zc**(-j-2)).mean()
        pred=(-1)**j*factorial(j+2)/2*I1*Xl*factorial(l+Mp-1)/factorial(l)/factorial(Mp)*cj
        if not abs(num-pred)<1e-12*size or (abs(pred)>1e-9*size and not abs(num-pred)<1e-10*abs(pred)): raise ValueError((num,pred,size))
        print('3 c=0 m=%d j=%d'%(m,j), num, pred)
# c = -1, L = B = 0: formula of Step 3 for m=6 and m=12 (D has frequencies 0, 2, 6)
Dv=1.3*v[0]**2+.8*v[1]**2+.4*v[0]*v[1]+eps*np.cos(6*ph)
for m in (6,12):
    km=(-1)**m*sp.factorial2(2*m-1)/(4*sp.pi)*((1+T**2)**(-m-sp.Rational(1,2))+sp.diff(T*(1+T**2)**(-m-sp.Rational(1,2)),T)/2)
    mb=m//2-1; k0=sp.lambdify(T,km,'numpy')(t2); Iq=[(wt2*t2**(2*i)*k0).sum() for i in range(mb)]
    for J in (0,1):
        kj=sp.lambdify(T,sp.diff(km,T,2*J),'numpy')(t2); SN=(a*t2[:,None]**2+Dv)**(mb+J)/(mb+J)
        num=((wt2*kj)@SN*np.exp(1j*m*ph)).mean(); pred=0
        for i in range(mb):
            l=mb-i; prod=np.prod([2*J+2*e-1 for e in range(1,i+1)]) if i else 1
            pred+=(np.exp(1j*m*ph)*Dv**l).mean()*(2*a)**i*Iq[i]/factorial(l)/factorial(2*i)*prod
        print('3 c=-1 m=%d J=%d'%(m,J), *near(num, pred*factorial(mb+J-1)*a**J*factorial(2*J)/factorial(J), 1e-10))
# 4. quartic class: H(d)K paired with H on the sphere, H harmonic of degree 4
H=sp.expand(x**4-6*x**2*z**2+z**4)
HK=sum(c*sp.diff(K,*[(vv,e) for vv,e in zip(X,mon) if e]) for mon,c in sp.Poly(H,*X).terms())
h=lam(H)(*U.T)
print('4', *near((W*lam(HK)(*U.T)*h).sum(), 2*np.pi*35/8*24*(W*g*h*h).sum()))
# 5. symbolic: L on plane waves
w=sp.Matrix([sp.Rational(2,7),sp.Rational(3,7),sp.Rational(6,7)]); xv=sp.Matrix(X)
u3=(w.T*xv)[0]**3; gr=sp.Matrix([sp.diff(u3,c) for c in X]); F=gr-xv*(xv.T*gr)[0]; sv=(w.T*xv)[0]
d5=(sp.simplify(sum(sp.diff(F[i],X[i]) for i in range(3))-((1-sv**2)*6*sv-4*sv*3*sv**2))); print('5',d5)
if d5!=0: raise ValueError(d5)
