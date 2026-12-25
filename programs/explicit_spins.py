"""Theorem 5(b): signs of the growing part of the regular solution, in ball arithmetic. Python 3 with NumPy and python-flint (Arb).

Units m = 1. M, r, chi = a/M; delta = sqrt(M^2-a^2), r_+ = M+delta, N = nu_0(a)+2, calA = (r^2-N)^2+8Mr-2N-6a^2, calB = r^3-N r+2M.
Angular part (nu0). Even triples (psi,tau,U) with alpha = (-sqrt3 D psi, sqrt12 a sqrt(D) tau, U); the Euler equations of the form calQ_a are K v = nu v with
  D psi''-6y psi'-(6+a^2y^2)psi-4a^2 tau,   D tau''-4y tau'-(2+a^2y^2)tau-D psi+U,   (D U')'-a^2y^2 U+12a^2 D tau.
  For a polynomial v and a number nu the residual K v-nu v is computed completely; K is self-adjoint, so an eigenvalue lies within |K v-nu v|/|v| of nu. It is nu_0(a), because it is above max(-2,2a-6).
  v and nu come from an iteration in rounded numbers. Nothing is assumed about them: from the residual on every number carries its error bound.
Radial part (radial). r F = T', J' = 4T-(N-r^2)F, Delta F' = J-2Delta'F, start (F,J,T) = (calA, 2Delta' calA, 2Delta' calB) at r_+. Power series at r_+ in W = (r-r_+)/(2delta), used at W = 1/4, then
  Taylor polynomials of order 80 with steps (r-r_+)/8. Bound for the rest of a series: the last three coefficients satisfy |c_n| <= K/R^n, and the recurrences carry this over to all later n; the condition is checked.
Sign. At a point with 3r^2 > N, calA > 0, calB > 0 and T F > 0 the solution grows with the sign of T.
Limits: every sign is decided and the signs alternate; the first integral calA T-calB J+Delta calB'F contains 0 at the end. Controls: at a/M = 0 and 4/5 a change of sign inside
[.43808,.43809] and [.67024,.67026] (published thresholds .438081 and .670246); with nu_0+.05 in place of nu_0 no change of sign inside [.66,.68]."""
import sys
import numpy as np
from flint import arb, arb_mat, fmpq, ctx
ctx.prec=420
def Q(s): return arb(fmpq(*map(int,s.split('/')))) if '/' in s else arb(int(s))
def up(v): return arb(abs(v).upper())
def largest(*v):
    r=v[0]
    for t in v[1:]:
        if t>r: r=t
        elif not (t<=r): r=arb(r.max(t).upper())
    return r
def tail(K,q,n): return K*q**(n+1)/(1-q)                         # sum of K q^k over k>n
def horner(c,h):
    s=c[-1]
    for v in reversed(c[:-1]): s=s*h+v
    return s
def matrix(a2,n):
    """K on the coefficients of y^(2k), k = 0..n, of (psi,tau,U): dictionary (row,column) -> number, rows up to k = n+1"""
    E={}; m=n+2
    def add(i,k,j,l,v): E[(i*m+k,j*(n+1)+l)]=E.get((i*m+k,j*(n+1)+l),arb(0))+v
    for k in range(n+1):
        d=2*k
        for i,(p,q) in enumerate(((6,6),(4,2),(2,0))):           # D f''-p y f'-q f-a^2y^2 f
            if k: add(i,k-1,i,k,arb(d*(d-1)))
            add(i,k,i,k,arb(-d*(d-1)-p*d-q)); add(i,k+1,i,k,-a2)
        add(0,k,1,k,-4*a2); add(1,k,0,k,arb(-1)); add(1,k+1,0,k,arb(1)); add(1,k,2,k,arb(1)); add(2,k,1,k,12*a2); add(2,k+1,1,k,-12*a2)
    return E,m
def norm2(v,a2):
    """integral of 3D^2 psi^2+12a^2 D tau^2+U^2 over [-1,1]"""
    def I(c,w):
        s=[arb(0)]*(2*len(c)-1)
        for i,x in enumerate(c):
            for j,z in enumerate(c): s[i+j]+=x*z
        for _ in range(w): s=[(s[k] if k<len(s) else 0)-(s[k-1] if k else 0) for k in range(len(s)+1)]
        return sum((x*2/(2*k+1) for k,x in enumerate(s)),arb(0))
    return 3*I(v[0],2)+12*a2*I(v[1],1)+I(v[2],0)
def nu0(a,n=34):
    a2=a*a; E,m=matrix(a2,n); d=3*(n+1); E1,m1=matrix(a2,9); S=np.zeros((30,30))
    for (r,q),v in E1.items():
        i,k=divmod(r,m1)
        if k<=9: S[i*10+k,q]=float(v.mid())
    w=np.linalg.eigvals(S); nu=arb(float(max(w[abs(w.imag)<1e-6].real)))
    L=[[arb(0)]*d for _ in range(d)]
    for (r,q),v in E.items():
        i,k=divmod(r,m)
        if k<=n: L[i*(n+1)+k][q]=v.mid()
    x=[arb(1 if i==2*(n+1) else 0) for i in range(d)]
    for it in range(7):                                          # inverse iteration, no claim
        z=arb_mat([[L[i][j]-(nu if i==j else 0) for j in range(d)] for i in range(d)]).solve(arb_mat([[t] for t in x])); z=[z[i,0].mid() for i in range(d)]
        k=max(range(d),key=lambda i:float(abs(z[i]))); new=(nu+x[k]/z[k]).mid(); x=[(t/z[k]).mid() for t in z]; dif=float(abs(new-nu))
        if it>=1: nu=new
        if it>=1 and dif<1e-45: break
    nu=nu.mid(); res=[arb(0)]*(3*m)                              # x and nu are exact numbers from here on
    for (r,q),v in E.items(): res[r]+=v*x[q]
    for i in range(3):
        for k in range(n+1): res[i*m+k]-=nu*x[i*(n+1)+k]
    eps=(norm2([res[i*m:(i+1)*m] for i in range(3)],a2)/norm2([x[i*(n+1):(i+1)*(n+1)] for i in range(3)],a2)).upper().sqrt().upper()
    if not (nu-eps>-2 and nu-eps>2*a-6): raise SystemExit('the eigenvalue is not separated')
    return arb(nu,eps),eps
def regular(M,dl,N,O=80):
    """a generator of (r-r_+, r, F, J, T) along the solution that is regular at r_+; send(h) asks for a step h, None for the standard step"""
    a2=M*M-dl*dl; rp=M+dl; d2=2*dl; e=N-rp*rp; A=(rp*rp-N)**2+8*M*rp-2*N-6*a2; B=rp**3-N*rp+2*M; F=[A]; G=[2*A]; T=[2*d2*B]        # G = J/(2delta)
    for n in range(O):
        f0=F[n]; f1=F[n-1] if n>=1 else 0; f2=F[n-2] if n>=2 else 0
        G.append((4*T[n]-e*f0+2*rp*d2*f1+d2*d2*f2)/(n+1)); T.append(d2*(rp*f0+d2*f1)/(n+1)); F.append((G[n+1]-(n+4)*f0)/(n+3))
    rho=Q('5/4'); W=Q('1/4'); K=arb(largest(*[up(v[k])/rho**k for k in range(O-2,O+1) for v in (F,G,T)]).upper())
    if not ((4+up(e)+2*rp*d2/rho+d2*d2/rho**2)/((O+1)*rho)<1 and d2*(rp+d2/rho)/((O+1)*rho)<1 and arb(1)/(O+3)+arb(O+4)/((O+3)*rho)<1): raise SystemExit('bound at the horizon')
    t=arb(0,tail(K,rho*W,O).upper()); f=horner(F,W)+t; j=(horner(G,W)+t)*d2; tt=horner(T,W)+t; r=rp+d2*W
    while True:
        h=yield r-rp,r,f,j,tt
        w=r-rp; D0=w*(w+d2); D1=2*w+d2; R=arb((w*fmpq(7,20)).lower()); F=[f]; G=[j]; T=[tt]; e=N-r*r
        if h is None: h=(w/8).mid()
        for n in range(O):
            f0=F[n]; f1=F[n-1] if n>=1 else 0; f2=F[n-2] if n>=2 else 0
            G.append((4*T[n]-e*f0+2*r*f1+f2)/(n+1)); T.append((r*f0+f1)/(n+1)); F.append((G[n]-(n+2)*D1*f0-(n+3)*f1)/((n+1)*D0))
        ix=range(O-2,O+1); K=arb(largest(*[up(F[k])*R**k for k in ix]).upper()); KT=arb(largest(*([up(T[k])*R**k for k in ix]+[up(R*(r+R)*K/(O+1))])).upper())
        KJ=arb(largest(*([up(G[k])*R**k for k in ix]+[up(R*(4*KT+(up(e)+2*r*R+R*R)*K)/(O+1))])).upper())
        if not R*KJ/((O+1)*D0)+(arb(O+2)/(O+1)*R*D1/D0+arb(O+3)/(O+1)*R*R/D0)*K<=K: raise SystemExit('bound of a Taylor step')
        q=up(h)/R; f=horner(F,h)+arb(0,tail(K,q,O).upper()); j=horner(G,h)+arb(0,tail(KJ,q,O).upper()); tt=horner(T,h)+arb(0,tail(KT,q,O).upper()); r=r+h
def sign(chi,M,add=None):
    M=Q(M); a=chi*M; N,eps=(arb(0),arb(0)) if a==0 else nu0(a); N=N+2+(0 if add is None else add); dl=(M*M-a*a).sqrt(); s=regular(M,dl,N); w,r,f,j,t=next(s)
    while float(r.mid())<60 and f.is_finite():
        A=(r*r-N)**2+8*M*r-2*N-6*a*a; B=r**3-N*r+2*M; Bp=3*r*r-N
        if Bp>0 and A>0 and B>0 and t*f>0:
            if not (A*t-B*j+w*(w+2*dl)*Bp*f).contains(0): return None,eps,r
            return (1 if t>0 else -1),eps,r
        w,r,f,j,t=s.send(None)
    return None,eps,r
if __name__=='__main__':
    good=True
    for chi,ks,add,want in (('0',('43808/100000','43809/100000'),None,True),('4/5',('67024/100000','67026/100000'),None,True),('4/5',('66/100','68/100'),Q('1/20'),False)):
        s=[sign(Q(chi),k,add)[0] for k in ks]; g=None not in s and (s[0]!=s[1])==want; good&=g
        print('CONTROL a/M=%s%s, mM=%s and %s: signs %s, %s'%(chi,'' if add is None else ', nu_0+.05',ks[0],ks[1],s,('ok' if want else 'no change, the wrong value is rejected') if g else 'FAILED'),flush=True)
    for d,ks in (('1/100000000',('19/50','3/5','6/5','37/20','11/5','49/20')),('1/25000',('4/5','39/40','3/2','12/5')),('3/100000',('3/5','1','17/10','12/5')),('1/1000000',('21/50','6/5','41/20','12/5'))):
        o=[sign(1-Q(d),k) for k in ks]; s=[q[0] for q in o]; g=None not in s and all(s[i]==-s[i+1] for i in range(len(s)-1)); good&=g
        print('1-a/M=%s, mM=%s: signs %s, error of nu_0 below %.1e, decided before r=%.2f: %s'%(d,', '.join(ks),s,max(float(q[1]) for q in o),max(float(q[2].mid()) for q in o)+.01,'at least %d thresholds'%(len(ks)-1) if g else 'FAILED'),flush=True)
    print('RESULT ALL CHECKS PASSED' if good else 'RESULT FAILED'); sys.exit(0 if good else 1)
