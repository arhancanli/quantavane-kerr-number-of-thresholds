"""Number of thresholds of the sector of Proposition 1, first program. Python 3 with NumPy, floating point, no error bounds; the theorems do not use it.

kappa = mM, chi = a/M, c = chi kappa (that is ma). Angular part: Galerkin method with Legendre polynomials for the quadratic form of the paper, nu = nu_0(c) its largest value.
Radial part: Runge-Kutta steps outwards from the horizon in the variable e, r = kappa + delta cosh(e), start vector (F,T) = (calA, 2 Delta' calB).
A threshold is a change of sign, in kappa, of the growing part of this solution.
Limits, fixed before the first run: (1) at the spins of the table of our first paper one root each, equal to the published value up to 1e-4, 1e-4, 1e-3, 2e-3;
(2) CONTROLS: nu + .05 in place of nu has to miss the published values by more than 1e-3; (3) at every spin the number of roots is odd and the same for two step sizes and two outer radii."""
import numpy as np
from numpy.polynomial import legendre as Le
yq,wq=Le.leggauss(60); D=1-yq**2
def basis(n=9):
    P=[];dP=[]
    for k in range(n):
        e=np.zeros(2*k+1);e[-1]=1; P.append(Le.legval(yq,e)); dP.append(Le.legval(yq,Le.legder(e)) if k else 0*yq)
    return np.array(P),np.array(dP)
P,dP=basis(); n=len(P); s=np.sqrt(D)
S=[(D*P, D*dP-2*yq*P,2),(s*P, s*dP-yq/s*P,1),(P,dP,0)]         # values, d/dy, spin
def G(a,b): return (a*wq)@b.T
Z=np.zeros((n,n)); K0=np.zeros((3*n,3*n)); Kc=K0.copy(); Kcc=K0.copy(); Mm=K0.copy()
for i,(v,dv,sp) in enumerate(S):
    sl=slice(i*n,(i+1)*n); K0[sl,sl]=-G(D*dv,dv)-sp*sp*G(v/D,v); Kcc[sl,sl]=-G(yq**2*v,v); Mm[sl,sl]=G(v,v)
for i,j,co in ((0,1,2.),(1,2,np.sqrt(12.))):
    b=co*G(s*S[i][0],S[j][0]); Kc[i*n:(i+1)*n,j*n:(j+1)*n]=b; Kc[j*n:(j+1)*n,i*n:(i+1)*n]=b.T
Li=np.linalg.inv(np.linalg.cholesky(Mm))
def nus(c): return np.linalg.eigvalsh(Li@(K0+c*Kc+c*c*Kcc)@Li.T)[::-1]

def nu0(c): return np.array([nus(t)[0] for t in np.atleast_1d(c)])
def grow(kap,chi,co=4.0,X=26.,h=.004,add=0.):
    kap=np.atleast_1d(kap).astype(float); c=chi*kap; N=nu0(c)+2+add; dl=kap*np.sqrt((1-chi)*(1+chi)); em=np.arccosh((X-kap)/dl); m=int(np.ceil(em.max()/h)); H=em/m
    xp=kap+dl; B=xp**3-N*xp+2*kap; A=(xp**2-N)**2+8*kap*xp-2*N-6*c*c
    T=2*(2*dl)*B
    F=1.0*A; V=0*F; z=0*F
    def rhs(e,F,V,T):
        x=kap+dl*np.cosh(e); sh=np.sinh(e); q=co*T-(N+4-x*x)*F
        return V, np.where(e<1e-9,q/6,q-5*V*np.cosh(e)/np.where(e<1e-9,1,sh)), dl*sh*x*F
    zeros=0*F
    for i in range(m):
        e=i*H; a1=rhs(e,F,V,T); a2=rhs(e+H/2,*(u+H/2*k for u,k in zip((F,V,T),a1))); a3=rhs(e+H/2,*(u+H/2*k for u,k in zip((F,V,T),a2))); a4=rhs(e+H,*(u+H*k for u,k in zip((F,V,T),a3)))
        Fn,V,T=[u+H/6*(p+2*q+2*r+t) for u,p,q,r,t in zip((F,V,T),a1,a2,a3,a4)]
        zeros+=(Fn*F<0); F=Fn
        if i%50==0: sc=1/(abs(F)+abs(V)+abs(T)); F,V,T=F*sc,V*sc,T*sc
    return np.sign(F),zeros
def roots(chi,co=4.0,lo=.12,hi=3.2,k=160,**kw):
    g=np.linspace(lo,hi,k); v,_=grow(g,chi,co,**kw); out=[]
    j=[i for i in range(k-1) if v[i]*v[i+1]<0]
    a,b=g[j].copy(),g[[i+1 for i in j]].copy(); va=v[j]
    for _ in range(4):
        if len(a)==0: break
        t=np.linspace(0,1,9)[None,:]; gg=(a[:,None]+(b-a)[:,None]*t); vv=grow(gg.ravel(),chi,co,**kw)[0].reshape(gg.shape)
        i=[int(np.argmax(vv[r,:-1]*vv[r,1:]<0)) for r in range(len(a))]
        a,b=gg[range(len(a)),i],gg[range(len(b)),[u+1 for u in i]]
    return (a+b)/2
if __name__=='__main__':
    ok=True
    for sp,ref,tol in ((0,.438081,1e-4),(.5,.670246,1e-4),(.8,1.203008,1e-3),(.9,1.547084,2e-3)):
        r=roots(2*sp/(1+sp*sp)); good=len(r)==1 and abs(r[0]-ref)<tol; ok&=good; print('a/M=%.4f'%(2*sp/(1+sp*sp)),np.round(r,6),ref,'ok' if good else 'FAILED',flush=True)
    for sp,ref in ((0,.438081),(.5,.670246)):
        r=roots(2*sp/(1+sp*sp),add=.05); bad=len(r)==0 or min(abs(r-ref))>1e-3; ok&=bad; print('control nu+.05:',np.round(r,5),'rejected' if bad else 'NOT REJECTED: FAILED')
    for d in (2e-3,1e-3,3e-4,1e-4,6e-5,4e-5,3e-5,2e-5,1e-5,1e-6,1e-8,1e-10):
        r=roots(1-d); r2=roots(1-d,h=.007,X=22.); same=len(r)==len(r2) and (abs(r-r2)<2e-3).all(); good=len(r)%2==1 and same; ok&=good
        print('1-a/M=%.0e'%d,len(r),np.round(r,4),'odd, same' if good else 'FAILED '+str(np.round(r2,4)),flush=True)
    print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); raise SystemExit(0 if ok else 1)
