"""Interval proof of inequality (J) of the paper and of W G >= K, second program. Python 3 with mpmath, about 15 seconds.

It shares no code with half_first.py. Differences: interval arithmetic of mpmath with 20 digits; the inequality is multiplied by P = Phi/(1-x), so that nothing is
divided by Phi; V and e are taken from A/(r^2 Sigma) and its derivative, not from the simplified formulas; for x >= .875 P is bounded by lower and upper Riemann sums of
the increasing function t^2 g. With w = x^2 g, S = 1+x+...+x^(m-4), th = sin^2 or 1, br the bracket of T0, the inequalities are
 (J') m(m-3)x^(m-4)P + br S^2 - (4k th/(eta V^2)) x^3[ze(6w+S)+x ze_x w]P - 4 eh[(3x-m x^(m-2))P - x^2 w S] >= 0,
 (K') (eta/2) S V^2 >= k th ze x^3 P.
Also: the way from the original expression to (J) is tested at random points with 30 digits, by numerical differentiation of the original expression (relative error below 1e-12).
The volume of the proved boxes is added up in exact fractions and has to be 1. CONTROL: at a/M = .65 case 1 has to be violated, as an interval statement."""
import sys,random,time
from fractions import Fraction as Fr
from mpmath import iv,mp,mpf
iv.dps=20; mp.dps=30; t0=time.time()
def I(a,b=None): return iv.mpf([a,a if b is None else b])
q=lambda a,b=1: iv.mpf(a)/b
def pw(x,n):                                   # x>=0: monotone
    return iv.mpf([(I(x.a)**n).a,(I(x.b)**n).b]) if n else iv.mpf(1)
def lg(n,x):                                   # x^n ln x on [a,b] in [0,1]; decreasing up to exp(-1/n), then increasing
    f=lambda t: iv.mpf(0) if t==0 else I(t)**n*iv.log(I(t))
    u,v=f(x.a),f(x.b); lo=min(u.a,v.a); c=iv.exp(-q(1,n))
    if x.a<=c.b and x.b>=c.a: lo=min(lo,(-1/(n*iv.e)).a)
    return iv.mpf([lo,max(u.b,v.b)])
class Case:
    def __init__(s,m,eta,chi,full):
        s.m=m; s.full=full; s.eta=q(*eta); s.J=range(-3,m-6); c=q(*chi); t=(1-iv.sqrt(1-c*c))/c; s.sig=(t*t).b
        s.g1=sum((q(1,j+4) for j in s.J),iv.mpf(0)); s.g0=s.g1-sum((q(1,j+1) for j in s.J if j!=-1),iv.mpf(0))
    def w(s,x): return s.g0*pw(x,2)+lg(2,x)+sum((pw(x,j+3)*q(1,j+1) for j in s.J if j!=-1),iv.mpf(0))
    def Ph(s,x): return -(s.g0*pw(x,3)/3+lg(3,x)/3-pw(x,3)/9+sum((pw(x,j+4)*q(1,(j+1)*(j+4)) for j in s.J if j!=-1),iv.mpf(0)))
    def P(s,x):
        if x.a>=.875:                          # mean of w over [x,1], increasing in x: bounds from the two ends
            n=16; lo=sum(s.w(I(x.a)+(1-I(x.a))*q(i,n)).a for i in range(n))/n; e=I(x.b); hi=sum(s.w(e+(1-e)*q(i+1,n)).b for i in range(n))/n
            return iv.mpf([lo*(1-mpf(10)**-15),hi*(1+mpf(10)**-15)])
        return s.Ph(x)/(1-x)
    def ev(s,x,u,g):
        m=s.m; w=s.w(x); P=s.P(x); S=sum((pw(x,j) for j in range(m-3)),iv.mpf(0)); x2=pw(x,2); C=1-u
        d=1+g*C*x2; n=(1+g*x2)*(1+g*x2)-g*x2*(1-x)*(1-g*x)*u; V=n/d
        nx=4*g*(1+g*x2)-g*u*(2*(1-x)*(1-g*x)-x*(1-g*x)-g*x*(1-x)); eh=(nx/n-2*g*C/d)/2
        k=q(99,8)*g*(1+g)*(1+g); z=1+g*x2/3; ze=z*z; zxx=q(4,3)*g*x2*z     # x ze_x
        th=u
        if s.full: th=iv.mpf(1) if w.b<=0 else (u if w.a>=0 else iv.mpf([min(1,u.a),1]))
        br=1-s.eta*d/(1-g*x)
        j=m*(m-3)*pw(x,m-4)*P+br*S*S-4*k*th/(s.eta*V*V)*pw(x,3)*(ze*(6*w+S)+zxx*w)*P-4*eh*((3*x-m*pw(x,m-2))*P-x2*w*S)
        return j, s.eta/2*S*V*V-k*th*ze*pw(x,3)*P
    def run(s,nx=32,cap=60000,tmax=100):
        st=[(Fr(i,nx),Fr(i+1,nx),Fr(0),Fr(1),Fr(0),Fr(1)) for i in range(nx)]; n=0; vol=Fr(0); left=[]
        f=lambda a:mpf(a.numerator)/a.denominator               # dyadic, exact
        while st:
            a,b,c,d,e,h=st.pop(); n+=1; j,k=s.ev(I(f(a),f(b)),I(f(c),f(d)),iv.mpf([f(e),f(h)])*s.sig)
            if j.a>=0 and k.a>=0: vol+=(b-a)*(d-c)*(h-e); continue
            if n>cap or time.time()-t0>tmax or b-a<Fr(1,2**16): left.append((a,b,c,d,e,h)); continue
            W=((b-a)*6,d-c,(h-e)*2); i=W.index(max(W))
            if i==0: t=(a+b)/2; st+=[(a,t,c,d,e,h),(t,b,c,d,e,h)]
            elif i==1: t=(c+d)/2; st+=[(a,b,c,t,e,h),(a,b,t,d,e,h)]
            else: t=(e+h)/2; st+=[(a,b,c,d,e,t),(a,b,c,d,t,h)]
        return n,len(left),vol
def reduction(m,eta,R):
    """original: (W f0')'+(f0/Phi)[(W Phi')'+W(Sigma/Delta)f0]-4(K Phi')' (r derivatives) against -eta W x^4 (lhs-rhs of (J))"""
    x0=mpf(R.uniform(.1,.87)); u=mpf(R.random()); g=mpf(R.uniform(.01,.07)); eta=mpf(eta); J=range(-3,m-6); r0=1/x0
    g1=sum(mpf(1)/(j+4) for j in J); g0=g1-sum(mpf(1)/(j+1) for j in J if j!=-1)
    G=lambda x:g0+mp.log(x)+sum(x**(j+1)/(j+1) for j in J if j!=-1)
    Phi=lambda r: mp.quad(lambda t:t*t*G(t),[1/r,1]); Ph1=lambda r: G(1/r)/r**4     # d Phi/dr = x^4 g
    Sg=lambda r:r*r+g*(1-u); De=lambda r:(r-1)*(r-g); A=lambda r:(r*r+g)**2-g*De(r)*u; W=lambda r:(A(r)/Sg(r))**2
    k=mpf(99)/8*g*(1+g)**2; K=lambda r:k*u/r**2*(1+g/(3*r*r))**2; f0=lambda r:eta*(r**-3-r**-m); f1=lambda r:eta*(-3*r**-4+m*r**(-m-1))
    D=lambda F:mp.diff(F,r0); P=Phi(r0)
    X=D(lambda r:W(r)*f1(r))+f0(r0)/P*(D(lambda r:W(r)*Ph1(r))+W(r0)*Sg(r0)/De(r0)*f0(r0))-4*D(lambda r:K(r)*Ph1(r))
    c=Case(m,(17,20) if m==9 else (93,100),(1,2),False); iv.dps=30; j=c.ev(I(x0),I(u),I(g))[0]; iv.dps=20
    Pb=P/(1-x0); J0=mp.make_mpf(j._mpi_[0])*x0**2/Pb                                     # (J') = (J) P/x^2
    Y=-eta*W(r0)*x0**4*J0
    return abs(X-Y)/(abs(X)+abs(Y))
if __name__=='__main__':
    R=random.Random(5); rd=[max(reduction(m,e,R) for _ in range(4)) for m,e in ((9,'.85'),(11,'.93'))]; ok=max(rd)<1e-12; print('reduction to (J), worst relative difference',[mp.nstr(v,3) for v in rd],flush=True)
    for m,eta,chi,full in ((9,(17,20),(2,5),False),(11,(93,100),(1,2),True)):
        n,l,v=Case(m,eta,chi,full).run(); ok&=(l==0 and v==1); print('m',m,'a/M',chi,'boxes',n,'left',l,'volume proved',v,'%.0fs'%(time.time()-t0),'proved' if l==0 and v==1 else 'FAILED',flush=True)
    C=Case(9,(17,20),(13,20),False); V=[i for i in range(5,100,5) if C.ev(I(mpf(i)/100),I(1),I(C.sig))[0].b<0]; ok&=len(V)>0; print('control a/M=.65 proved violations at 100x =',V)
    print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); sys.exit(0 if ok else 1)
