"""Program for Theorem 7 (exactly one threshold for |a|/M <= 1-1/24000), ball arithmetic with python-flint. The rules that it uses are proved in Section 9 of the paper.
Names: units with field mass 1; kappa = M, c = a, x = r, B and A = the polynomials calligraphic B and A of the paper, delta = sqrt(M^2-a^2), index m = the signed count of zeros of T.
usage: cells.py CHI_LO CHI_HI LISTFILE SECONDS [KLO KHI [MINWIDTH]]   (fractions; the region is KLO <= kappa <= KHI, default [2/11,2], and CHI_LO <= a/M <= CHI_HI)
A rectangle [ka,kb]x[da,db] of the (kappa,delta) plane is closed by one of two tests:
(A) min over z of 2x^2-4sqrt(Delta) at the corner (ka,da) is larger than max c nu0'(c) on the rectangle: at every threshold in it the growing part of the wave changes its sign in the same direction;
(B) index m=0 at the two points (ka-tL,da,nu_hi) and (kb+tL,db,nu_lo), L=ln(db/da), sqrt(t)>=sqrt2-sqrt(ka-tL), nu_hi>=nu0>=nu_lo on the rectangle, and B(x_+)<0, C>0 on the whole box: there is no threshold in it.
Otherwise it is halved. nu_lo and nu_hi are taken at the ends because nu0 grows on [0,2] (proved by hand in the paper). The list of rectangles is written to LISTFILE; cover.py checks in exact fractions that it covers the region.
Every rectangle that meets the region has to be closed; if one is left (at the smallest width or for time), the last line is RESULT LEFT OPEN and the exit code is 1.
CONTROLS (run at the start): the index at a/M=.8 changes from 0 to 1 between kappa=.67024 and .67026; it is -1 at 1-a/M=1e-6, kappa=1.2, between two known thresholds; nu0(1) in [1.98,2.0]."""
import sys,time,math
from functools import lru_cache
import numpy as np
from flint import arb,arb_mat,fmpq,ctx
ctx.prec=200
def A(q): return arb(q)
def up(v): return arb(abs(v).upper())
# ---------- angular eigenvalue (method of explicit_spins.py, residual of a self-adjoint operator) ----------
def matrix(a2,n):
    E={}; m=n+2
    def add(i,k,j,l,v): E[(i*m+k,j*(n+1)+l)]=E.get((i*m+k,j*(n+1)+l),arb(0))+v
    for k in range(n+1):
        d=2*k
        for i,(p,q) in enumerate(((6,6),(4,2),(2,0))):
            if k: add(i,k-1,i,k,arb(d*(d-1)))
            add(i,k,i,k,arb(-d*(d-1)-p*d-q)); add(i,k+1,i,k,-a2)
        add(0,k,1,k,-4*a2); add(1,k,0,k,arb(-1)); add(1,k+1,0,k,arb(1)); add(1,k,2,k,arb(1)); add(2,k,1,k,12*a2); add(2,k+1,1,k,-12*a2)
    return E,m
def norm2(v,a2):
    def I(c,w):
        s=[arb(0)]*(2*len(c)-1)
        for i,x in enumerate(c):
            for j,z in enumerate(c): s[i+j]+=x*z
        for _ in range(w): s=[(s[k] if k<len(s) else 0)-(s[k-1] if k else 0) for k in range(len(s)+1)]
        return sum((x*2/(2*k+1) for k,x in enumerate(s)),arb(0))
    return 3*I(v[0],2)+12*a2*I(v[1],1)+I(v[2],0)
NCALL=[0,0]
@lru_cache(maxsize=None)
def nu0(q,n=13):
    """ball with nu_0(a), a^2=q>0 an exact fraction"""
    NCALL[0]+=1
    a2=arb(q); a2f=float(a2.mid()); E,m=matrix(a2,n); d=3*(n+1); S=np.zeros((d,d))
    for (r,c),v in E.items():
        i,k=divmod(r,m)
        if k<=n: S[i*(n+1)+k,c]=float(v.mid())
    w=np.linalg.eigvals(S); nu=arb(float(max(w[abs(w.imag)<1e-6].real)))
    L=[[arb(0)]*d for _ in range(d)]
    for (r,c),v in E.items():
        i,k=divmod(r,m)
        if k<=n: L[i*(n+1)+k][c]=v.mid()
    x=[arb(1 if i==2*(n+1) else 0) for i in range(d)]
    for it in range(3):
        z=arb_mat([[L[i][j]-(nu if i==j else 0) for j in range(d)] for i in range(d)]).solve(arb_mat([[t] for t in x])); z=[z[i,0].mid() for i in range(d)]
        k=max(range(d),key=lambda i:float(abs(z[i]))); new=(nu+x[k]/z[k]).mid(); x=[(t/z[k]).mid() for t in z]
        if it>=1: nu=new
    nu=nu.mid(); res=[arb(0)]*(3*m)
    for (r,c),v in E.items(): res[r]+=v*x[c]
    for i in range(3):
        for k in range(n+1): res[i*m+k]-=nu*x[i*(n+1)+k]
    eps=(norm2([res[i*m:(i+1)*m] for i in range(3)],a2)/norm2([x[i*(n+1):(i+1)*(n+1)] for i in range(3)],a2)).upper().sqrt().upper()
    if not (nu-eps>-2 and nu-eps>2*a2.sqrt()-6): raise SystemExit('eigenvalue not separated')
    if not eps<arb(10)**-9: raise SystemExit('residual too large %s'%eps)
    return arb(nu,eps)
# ---------- index m of the regular solution at one point (kappa,delta,nu) ----------
O=40
def horner(c,h):
    s=c[-1]
    for v in reversed(c[:-1]): s=s*h+v
    return s
def rest(c,h):
    s=abs(c[-1])
    for v in reversed(c[1:-1]): s=s*h+abs(v)
    return s*h
def largest(*v):
    r=v[0]
    for t in v[1:]:
        if t>r: r=t
        elif not (t<=r): r=arb(r.max(t).upper())
    return r
def tail(K,q,n): return K*q**(n+1)/(1-q)
def index(kq,dq,nu,xmax=45):
    """m=(zeros of T with B>0)-(zeros of T with B<0); None if undecided. kq, dq exact, nu an exact number"""
    NCALL[1]+=1
    M=arb(kq); dl=arb(dq); N=nu+2; a2=M*M-dl*dl; rp=M+dl; d2=2*dl; e=N-rp*rp
    AA=lambda r:(r*r-N)**2+8*M*r-2*N-6*a2
    BB=lambda r:r**3-N*r+2*M
    A0=AA(rp); B0=BB(rp)
    if not B0<0: return None
    F=[A0]; G=[2*A0]; T=[2*d2*B0]
    for n in range(O):
        f0=F[n]; f1=F[n-1] if n>=1 else 0; f2=F[n-2] if n>=2 else 0
        G.append((4*T[n]-e*f0+2*rp*d2*f1+d2*d2*f2)/(n+1)); T.append(d2*(rp*f0+d2*f1)/(n+1)); F.append((G[n+1]-(n+4)*f0)/(n+3))
    rho=arb(fmpq(5,4)); W=arb(fmpq(1,4)); K=arb(largest(*[up(v[k])/rho**k for k in range(O-2,O+1) for v in (F,G,T)]).upper())
    if not ((4+up(e)+2*rp*d2/rho+d2*d2/rho**2)/((O+1)*rho)<1 and d2*(rp+d2/rho)/((O+1)*rho)<1 and arb(1)/(O+3)+arb(O+4)/((O+3)*rho)<1): return None
    ta=tail(K,rho*W,O)
    if not rest(T,W)+ta<abs(T[0]): return None
    t=arb(0,ta.upper()); f=horner(F,W)+t; j=(horner(G,W)+t)*d2; tt=horner(T,W)+t; r=rp+d2*W; m=0
    while True:
        B=BB(r)
        if 3*r*r>N and B>0 and AA(r)>0 and tt*f>0: return m
        if not r<xmax: return None
        w=r-rp; D0=w*(w+d2); D1=2*w+d2; R=arb((w*fmpq(7,20)).lower()); F=[f]; G=[j]; T=[tt]; e=N-r*r; h=(w/8).mid()
        for n in range(O):
            f0=F[n]; f1=F[n-1] if n>=1 else 0; f2=F[n-2] if n>=2 else 0
            G.append((4*T[n]-e*f0+2*r*f1+f2)/(n+1)); T.append((r*f0+f1)/(n+1)); F.append((G[n]-(n+2)*D1*f0-(n+3)*f1)/((n+1)*D0))
        ix=range(O-2,O+1); K=arb(largest(*[up(F[k])*R**k for k in ix]).upper()); KT=arb(largest(*([up(T[k])*R**k for k in ix]+[up(R*(r+R)*K/(O+1))])).upper())
        KJ=arb(largest(*([up(G[k])*R**k for k in ix]+[up(R*(4*KT+(up(e)+2*r*R+R*R)*K)/(O+1))])).upper())
        if not R*KJ/((O+1)*D0)+(arb(O+2)/(O+1)*R*D1/D0+arb(O+3)/(O+1)*R*R/D0)*K<=K: return None
        while True:                                            # shorter step if a zero of T is not cleanly counted
            q=up(h)/R; tT=tail(KT,q,O); tF=tail(K,q,O); t1=horner(T,h)+arb(0,tT.upper()); r1=r+h; dm=None
            if rest(T,h)+tT<abs(tt): dm=0
            elif rest(F,h)+tF<abs(f):                          # T'=rF has one sign: T is monotone on the step
                if tt*t1>0: dm=0
                elif tt*t1<0:
                    B1=BB(r1); inc=3*r*r>N
                    if B<0 and B1<0: dm=-1                      # B<0 at both ends and convex: B<0 between
                    elif B>0 and (inc or B1>0 and 3*r*r>N): dm=1
            if dm is not None: break
            h=(h/2).mid()
            if not h*1000>w: return None
        m+=dm; f=horner(F,h)+arb(0,tF.upper()); j=horner(G,h)+arb(0,tail(KJ,q,O).upper()); tt=t1; r=r1
# ---------- positivity of the crossing ----------
def gmin(kq,dq):
    """lower bound for min over z>=delta of g(z)=2(z+kappa)^2-4sqrt(z^2-delta^2); g is convex"""
    k=float(arb(kq).mid()); d=float(arb(dq).mid()); a,b=d,3.+d
    for _ in range(60):
        z=(a+b)/2
        if (z+k)*math.sqrt(max(z*z-d*d,0))-z<0: a=z
        else: b=z
    e=1e-7*(1+a); za,zb=arb(max(a-e,d*(1+1e-12)+0)),arb(a+e); K=arb(kq); D=arb(dq)
    if not za>D: return arb(-9)
    s=(za*za-D*D).sqrt(); ga=2*(za+K)**2-4*s; pa=4*(za+K)-4*za/s; pb=4*(zb+K)-4*zb/(zb*zb-D*D).sqrt()
    if not (pa<0 and pb>0): return arb(-9)
    return arb((ga+pa*(zb-za)).lower())
ETA=fmpq(1,2**16)
def cnup(q1,q2):
    """upper bound of c nu0'(c) for q1<=c^2<=q2: nu0+c^2 is convex, so nu0'(c)+2c <= its secant to the right of sqrt(q2)"""
    c2=arb(q2).sqrt(); q3=q2*(1+ETA); s=(nu0(q3)-nu0(q2)+arb(q3-q2))/(arb(q3).sqrt()-c2)
    return c2*s-2*arb(max(q1,fmpq(0)))
def dy(x,bits=20):                                             # nearby exact dyadic fraction
    e=math.frexp(x)[1]; return fmpq(int(round(x*2.0**(bits-e))),1)/fmpq(2)**(bits-e) if bits>=e else fmpq(int(round(x)))
def close(ka,kb,da,db):
    q2=kb*kb-da*da; q1=ka*ka-db*db
    if q2<=0: return None,0
    pos=gmin(ka,da)-cnup(q1,q2)
    if pos>0: return 'A',float(pos.lower())
    L=arb(db/da).log(); kf=float(arb(ka).mid()); Lf=float(L.mid()); k0=kf
    for _ in range(6):
        t=(math.sqrt(2)-math.sqrt(k0))**2 if k0<2 else 0.; k0=kf-t*Lf*1.0001-1e-7
        if k0<=kf/2: return None,1
    t=dy(t*1.00005+1e-9,30); s=dy(float((arb(t)*L).upper())*1.000001+1e-9,30); kl=ka-s; ku=kb+s
    if not (arb(t).sqrt()+arb(kl).sqrt()>=arb(2).sqrt() and arb(s)>=arb(t)*L and kl>0): return None,1
    nh=arb(nu0(q2).upper()); nl=arb(nu0(q1).lower()) if q1>fmpq(1,300) else arb(0)
    if not nl+1-(arb(ku+db))**2-arb(ku-da)/arb(ku+da)>0: return None,2                                        # B(x_+)<0 on all paths
    if not 4*nl*nl+10*nl+4-18*arb(ku*ku-da*da)>0: return None,3                                              # C>0 on all paths
    if index(kl,da,nh)!=0: return None,4
    if index(ku,db,nl)!=0: return None,5
    return 'B',float(s)
def controls():
    r=fmpq(3,5); ok=True
    for kq,want in ((fmpq(67024,100000),0),(fmpq(67026,100000),1)):
        n=nu0(kq*kq*fmpq(16,25)); m=[index(kq,kq*r,arb(x)) for x in (n.lower(),n.upper())]; g=m==[want]*2; ok&=g; print('control a/M=.8 kappa',float(kq),'index',m,g)
    kq=fmpq(6,5); d=dy(1.2*math.sqrt(2e-6-1e-12),40); m=index(kq,d,arb(nu0(kq*kq-d*d).mid())); g=m==-1; ok&=g; print('control 1-a/M=1e-6 kappa 1.2 index',m,g)
    n=nu0(fmpq(1)); g=bool(n>1.98 and n<2); ok&=g; print('control nu0(1)=',float(n.mid()),g,flush=True); return ok
if __name__=='__main__':
    P=lambda s: fmpq(*map(int,s.split('/'))); lo,hi=P(sys.argv[1]),P(sys.argv[2]); out=open(sys.argv[3],'w'); T0=time.time(); lim=float(sys.argv[4]); mw=float(sys.argv[7]) if len(sys.argv)>7 else 1e-5; nW=nT=0
    ok=controls(); print('controls %.1f s'%(time.time()-T0),flush=True)
    K0,K1=(P(sys.argv[5]),P(sys.argv[6])) if len(sys.argv)>6 else (fmpq(2,11),fmpq(2)); r2lo,r2hi=1-hi*hi,1-lo*lo                                                        # delta^2/kappa^2 in [r2lo,r2hi]
    D0=dy(float(arb(K0).mid())*math.sqrt(float(arb(r2lo).mid()))*.999); D1=dy(float(arb(K1).mid())*math.sqrt(float(arb(r2hi).mid()))*1.001)
    assert D0*D0<=r2lo*K0*K0 and D1*D1>=r2hi*K1*K1
    st=[(K0,K1,D0,D1)]; cnt={'A':0,'B':0,'out':0}; left=[]; why={}; mp=9.
    while st:
        ka,kb,da,db=c=st.pop()
        if db*db<r2lo*ka*ka or da*da>r2hi*kb*kb: cnt['out']+=1; continue
        if time.time()-T0>lim: left.append(c); nT+=1; continue
        fk=float(arb(kb-ka).mid()); Lf=float(arb(db/da).log().mid()); km=float(arb(ka).mid())
        if fk<.4 and Lf<1.0:
            res,v=close(ka,kb,da,db)
            if res:
                cnt[res]+=1; out.write('%s %s %s %s %s\n'%(res,ka,kb,da,db))
                if res=='A': mp=min(mp,v)
                continue
            why[v]=why.get(v,0)+1
            if fk<mw: left.append(c); nW+=1; continue
        t=(1.41422-math.sqrt(min(km,2)))**2; dd=float(arb(da).mid()); cc=max(km*km-dd*dd,.01)**.5
        if fk*4.6>Lf*(4.4*t+2.4*dd*dd/cc+1.5*dd): x=(ka+kb)/2; st+=[(x,kb,da,db),(ka,x,da,db)]
        else: x=dy(math.sqrt(float(arb(da*db).mid()))); st+=[(ka,kb,x,db),(ka,kb,da,x)]
    ok&=not left
    print('a/M in [%s,%s], kappa in [%s,%s]: closed A %d, B %d, outside %d, left %d (not closed at the smallest width %d, not treated for time %d); failed tries by reason %s; calls nu0 %d index %d; %.1f s'%(lo,hi,K0,K1,cnt['A'],cnt['B'],cnt['out'],len(left),nW,nT,why,NCALL[0],NCALL[1],time.time()-T0))
    for c in left[:6]: print('left',[round(float(arb(x).mid()),6) for x in c])
    print('RESULT ALL CLOSED' if ok else 'RESULT LEFT OPEN'); sys.exit(0 if ok else 1)
