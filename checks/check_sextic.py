"""Exact rational check of the two tables and the determinant in the proof of the theorem on sextic surfaces,
and a floating-point check of the lemma on moments (kernel |x|)."""
import sympy as sp, numpy as np
t,u=sp.symbols('t u'); R=sp.Rational
def need(ok):
    if not ok: raise ValueError('check failed')
def I(l,m,p,j):   # (1/2) int_{-1}^1 (d/dt)^m P_l(t) (1-t^2)^p t^(2j) dt
    return sp.integrate(sp.expand(sp.diff(sp.legendre(l,t),t,m)*(1-t**2)**p*t**(2*j)),(t,-1,1))/2
Z={l:[I(l,0,4,0),I(l,0,4,1),I(l,0,4,2),I(l,0,5,1),I(l,0,6,0)] for l in (6,8)}
M={l:[I(l,2,p,j) for p in (4,6) for j in (0,1)] for l in (6,8)}
print('zonal rows',Z); print('order-two rows',M)
need(Z[6]==[R(-512,45045),R(4096,765765),R(1536,1616615),R(12800,2909907),R(-20480,969969)])
need(Z[8]==[R(128,109395),R(-3968,2078505),R(128,440895),R(-6400,2909907),R(5120,969969)])
need(M[6]==[R(128,429),R(-128,429),R(2048,2431),R(-2048,10659)])
need(M[8]==[0,R(256,2431),R(-12288,46189),R(8192,46189)])
r,rb=sp.symbols('r rb')
det=(M[6][0]*r+M[6][1])*(M[8][2]*rb+M[8][3])-(M[8][0]*r+M[8][1])*(M[6][2]*rb+M[6][3])
n=sp.expand(det/(M[6][0]*M[8][2])); print('normalised determinant',n)
need(n==sp.expand(r*rb-R(2,3)*r+R(2,17)*rb+R(7,17)))
c=[a+2*b for a,b in zip(Z[6],Z[8])]; print('row 6 + 2 row 8',c); need(c[0]<0 and c[3]==0 and c[4]<0)
# D|x| on the sphere = -S_l/(2l-1)+S_{l-2},  S_l = D(1/|x|) on the sphere, D=(d1+i d2)^m d3^(l-m)
x,y,z=sp.symbols('x y z',real=True); rho=sp.sqrt(x*x+y*y+z*z)
for l,m in ((5,2),(6,3),(6,0),(8,5)):
    def D(f):
        f=sp.diff(f,z,l-m)
        for _ in range(m): f=sp.diff(f,x)+sp.I*sp.diff(f,y)
        return f
    g=sp.lambdify((x,y,z),D(rho),'numpy'); h=sp.lambdify((x,y,z),D(1/rho),'numpy')
    zz,w=np.polynomial.legendre.leggauss(40); s=np.sqrt(1-zz**2); a=g(s,0*s,zz)+h(s,0*s,zz)/(2*l-1)
    Pl=sp.lambdify(t,(1-t**2)**R(m,2)*sp.diff(sp.legendre(l-2,t),t,m),'numpy')(zz)
    co=(w*a*Pl).sum()/(w*Pl*Pl).sum(); res=abs(a-co*Pl).max()/abs(a).max(); need(res<1e-13); print('kernel |x|: l,m',l,m,'residual',res)
print('ok')
