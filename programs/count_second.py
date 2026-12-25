"""Number of thresholds of the sector of Proposition 1, second program. Python 3 with NumPy, floating point, no error bounds; the theorems do not use it.

It shares no code with count_first.py. kappa = mM, c = ma, d = 1-a/M. Angular part: Chebyshev collocation in y^2 for the differential equations themselves, with a test of the
two first order relations p = 0, w = 0 of the paper. Radial part: Frobenius series at the horizon, Taylor series with steps proportional to the distance from the horizon, one solution
from the horizon and one from r = 60 inwards, sign of their Wronskian at a matching radius. After every step the vector is projected onto the first integral; without this
rounding errors feed the solution that violates it, and the count fails for d < 1e-12.
Unknowns (F,T,J), J = Delta F'+2 Delta' F: T' = rF, J' = 4T-(N-r^2)F, first integral calA T + Delta calB' F - calB J = 0.
Limits: (1) at the spins of the table of our first paper one root each, equal to the published value up to 2e-5 (last one 1e-4); (2) at d = 1e-3, 3e-5, 1e-6, 1e-8 the number of
roots of count_first.py, each root within 3e-4; (3) residual of the two first order relations below 1e-8, Wronskian constant to 1e-6;
(4) prediction from the law "one pair more for each factor of about 730", written down before the run: at d = 1e-12, 1e-20, 1e-30, 1e-40 the number is odd and within 2 of
1+2 floor(1+ln(5e-5/d)/6.6), and the same for a finer grid and another matching radius.
CONTROLS: nu + .05 moves the root at a/M = .8 by more than 1e-3; with nu-1, where nothing oscillates near the horizon, the 5 roots at 1e-8 must not appear."""
import numpy as np, math
def cheb(n,a,b):
    k=np.arange(n+1); x=np.cos(np.pi*k/n); c=np.ones(n+1); c[0]=c[-1]=2; c*=(-1.)**k; X=x[:,None]-x[None,:]
    M=np.outer(c,1/c)/(X+np.eye(n+1)); M-=np.diag(M.sum(1)); return a+(b-a)*(x+1)/2, M*2/(b-a)
nw=16; w,Dw=cheb(nw,0,1); D2=Dw@Dw; Id=np.eye(nw+1); O=0*Id; dg=lambda v:np.diag(v)
def L(k): return dg(4*w*(1-w))@D2+dg(2*(1-w)-4*k*w)@Dw
def ang(c):
    K=np.block([[L(3)-dg(6+c*c*w),2*c*Id,O],[dg(2*c*(1-w)),L(2)-dg(2+c*c*w),3*c*Id],[O,dg(4*c*(1-w)),L(1)-dg(c*c*w)]])
    e,V=np.linalg.eig(K); i=np.argmax(e.real); v=V[:,i].real; v=v/abs(v).max(); p2,p1,p0=v[:nw+1],v[nw+1:2*nw+2],v[2*nw+2:]
    r1=c*p2+Dw@p1; r2=-2*(1-w)*(Dw@p2)+4*p2+c*p1+3*(Dw@p0); s=np.sort(e.real)[::-1]
    return e[i].real,max(abs(r1).max(),abs(r2).max()),s[1]
nc=44; cn=(1-np.cos(np.pi*np.arange(nc+1)/nc))*1.65; an=[ang(c) for c in cn]; nun=np.array([a[0] for a in an]); bw=(-1.)**np.arange(nc+1); bw[0]*=.5; bw[-1]*=.5
def nu0(c):
    c=np.atleast_1d(c); df=c[:,None]-cn[None,:]; hit=abs(df)<1e-14; df[hit]=1; q=bw/df; r=(q@nun)/q.sum(1); h=hit.any(1); r[h]=nun[np.argmax(hit[h],1)]; return r
def norm(F,T,J,lg): s=np.maximum(np.maximum(abs(F),abs(T)),abs(J)); return F/s,T/s,J/s,lg+np.log(s)
def step(F,T,J,rho,h,de,ka,N,nt=70):
    """Taylor step about r=r_+ + rho (rho>0)"""
    r=ka+de+rho; D0=rho*(rho+2*de); D1=2*(rho+de); f=[F];t=[T];j=[J]
    for n in range(nt):                       # coefficients already multiplied by h^n (no overflow for small rho)
        f1=h*f[n-1] if n>0 else 0*F; f2=h*h*f[n-2] if n>1 else 0*F
        f.append(h*(j[n]-2*(D1*f[n]+2*f1)-D1*n*f[n]-(n-1)*f1)/(D0*(n+1))); t.append(h*(r*f[n]+f1)/(n+1)); j.append(h*(4*t[n]-N*f[n]+r*r*f[n]+2*r*f1+f2)/(n+1))
    S=lambda a: sum(a[::-1]); return S(f),S(t),S(j)
def AB(r,ka,N,c): return r**4-2*N*r*r+8*ka*r+N*N-2*N-6*c*c, r**3-N*r+2*ka, 3*r*r-N
def proj(F,T,J,rho,rp,de,ka,N,c):
    A,B,Bp=AB(rp+rho,ka,N,c); n=(rho*(rho+2*de)*Bp,A,-B); l=(n[0]*F+n[1]*T+n[2]*J)/(n[0]**2+n[1]**2+n[2]**2); return F-l*n[0],T-l*n[1],J-l*n[2]
def solve(ka,d,rm,add=0.,X=60.):
    """returns sine-like matching quantity (sign matters) and log|Delta^2 w| at radius rho=rm"""
    ka=np.atleast_1d(ka).astype(float); c=(1-d)*ka; N=nu0(c)+2+add; de=ka*math.sqrt(d*(2-d)); rp=ka+de
    A,B,_=AB(rp,ka,N,c); D1=2*de; f=[A+0.]; t=[2*D1*B]; j=[2*D1*A]                          # Frobenius: J0=2Delta'F0, A T0=B J0
    # variable x=(r-r_+)/de: f_n scaled by de^n
    for n in range(1,90):
        g1=f[n-1]; g2=f[n-2] if n>1 else 0*ka; g3=f[n-3] if n>2 else 0*ka
        t.append(de*(rp*g1+de*g2)/n); j.append(de*(4*t[n-1]-N*g1+rp*rp*g1+2*rp*de*g2+de*de*g3)/n)
        f.append((j[n]-(n+3)*de*g1)/(D1*(n+2)))
    lg=0*ka; F,T,J=[sum(a[n]*.8**n for n in range(89,-1,-1)) for a in (f,t,j)]; F,T,J,lg=norm(F,T,J,lg)
    rho=.8*de
    while True:
        h=np.minimum(np.minimum(.5*rho,1.5),rm-rho)
        if (rm-rho<=1e-14*rm).all(): break
        F,T,J=step(F,T,J,rho,h,de,ka,N); rho=rho+h; F,T,J=proj(F,T,J,rho,rp,de,ka,N,c); F,T,J,lg=norm(F,T,J,lg)
    a=(F,T,J); la=lg
    rho=X+0*ka; r=rp+rho; A,B,Bp=AB(r,ka,N,c); Dl=rho*(rho+2*de); F=1+0*ka; T=-r; J=(A*T+Dl*Bp*F)/B; F,T,J,lg=norm(F,T,J,0*ka)
    while (rho>rm*(1+1e-14)).any():
        h=np.maximum(np.maximum(-.3*rho,-1.5),rm-rho); F,T,J=step(F,T,J,rho,h,de,ka,N); rho=rho+h; F,T,J=proj(F,T,J,rho,rp,de,ka,N,c); F,T,J,lg=norm(F,T,J,lg)
    b=(F,T,J); r=rp+rm; A,B,Bp=AB(r,ka,N,c); Dl=rm*(rm+2*de); n=(Dl*Bp,A,-B)
    cr=(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]); W=sum(x*y for x,y in zip(cr,n)); nn=sum(x*x for x in n)
    return W/np.sqrt(nn),np.log(abs(W/nn))+la+lg+2*np.log(Dl)
def roots(d,rm=1.,lo=.1,hi=3.2,k=2400,add=0.,it=26):
    g=np.linspace(lo,hi,k); v=solve(g,d,rm,add)[0]; j=np.where(v[:-1]*v[1:]<0)[0]; a,b,va=g[j].copy(),g[j+1].copy(),v[j].copy()
    if len(j)==0: return a
    for _ in range(it):
        m=(a+b)/2; vm=solve(m,d,rm,add)[0]; L_=vm*va>0; a=np.where(L_,m,a); va=np.where(L_,vm,va); b=np.where(L_,b,m)
    return (a+b)/2
if __name__=='__main__':
    ok=True; res=max(a[1] for a in an[1:]); g=res<1e-8; ok&=g; print('residual of the two first order relations, max over c in (0,3.3]: %.1e'%res,g,'| second eigenvalue max',round(max(a[2] for a in an),4),flush=True)
    c0=np.array([.01,.02]); print('nu0/c^2 at small c',nu0(c0)/c0**2,'(11/3)'); cc=np.linspace(.2,3,2801); q2=nu0(cc)-cc**2-.25; z=np.where(q2[:-1]*q2[1:]<0)[0]; print('q^2=0 at',cc[z].round(3),'max q^2',q2.max().round(4),'at',cc[q2.argmax()].round(3))
    for d in (1e-3,1e-6):
        l1=solve([.5,1.,2.],d,1.)[1]; l2=solve([.5,1.,2.],d,2.3)[1]; e=abs(np.expm1(l1-l2)).max(); g=e<1e-6; ok&=g; print('Wronskian constancy d=%.0e: %.1e'%(d,e),g)
    for sp,ref,tol in ((0,.438081,2e-5),(.5,.670246,2e-5),(.8,1.203008,2e-5),(.9,1.547084,1e-4)):
        d=1-2*sp/(1+sp*sp); r=roots(d,k=400); g=len(r)==1 and abs(r[0]-ref)<tol; ok&=g; print('a/M=%.4f'%(1-d),r.round(7),ref,'ok' if g else 'FAILED',flush=True)
    r=roots(.2,k=400,add=.05); g=len(r)==0 or min(abs(r-.670246))>1e-3; ok&=g; print('control nu+.05',r.round(5),'rejected' if g else 'NOT REJECTED: FAILED')
    r=roots(1e-8,k=1200,add=-1.); g=len(r)!=5; ok&=g; print('control nu-1 at 1e-8:',len(r),r.round(4),'rejected' if g else 'NOT REJECTED: FAILED',flush=True)
    log={1e-3:[1.836],3e-5:[.786,1.2055,2.1454],1e-6:[.5157,1.8085,2.2675],1e-8:[.4322,.8339,1.5446,2.0938,2.3369]}
    for d,L0 in log.items():
        r=roots(d); g=len(r)==len(L0) and abs(r-np.array(L0)).max()<3e-4; ok&=g; print('1-a/M=%.0e'%d,len(r),r.round(6),'agrees with count_first.py, max diff %.1e'%abs(r-np.array(L0)).max() if len(r)==len(L0) else 'FAILED','ok' if g else 'FAILED',flush=True)
    lo,hi=4e-5,4.5e-5                                    # 3 roots at lo, 1 at hi
    for _ in range(14):
        m=(lo+hi)/2; n3=len(roots(m,lo=.93,hi=1.03,k=400)); lo,hi=(m,hi) if n3 else (lo,m)
    print('birth of the first pair: 1-a/M = %.5e, mM ='%lo,roots(lo,lo=.93,hi=1.03,k=400).round(4),flush=True)
    for d in (1e-12,1e-20,1e-30,1e-40):
        r=roots(d,k=1000,it=12); r2=roots(d,rm=1.7,k=1500,it=2); pr=1+2*math.floor(1+math.log(5e-5/d)/6.6); g=len(r)%2==1 and len(r)==len(r2) and abs(len(r)-pr)<=2; ok&=g; print('1-a/M=%.0e'%d,len(r),'second grid',len(r2),'predicted',pr,'ok' if g else 'FAILED',r.round(3) if len(r)<12 else '',flush=True)
    print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); raise SystemExit(0 if ok else 1)
