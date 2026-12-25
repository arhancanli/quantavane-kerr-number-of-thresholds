"""Interval proof of inequality (J) of the paper and of W G >= K, first program. Python 3, standard library only, some seconds.

For ALL 0 < x <= 1, 0 <= S2 = sin^2(theta) <= 1, 0 <= sigma = s^2 <= sigma*, with outward rounding after every operation (math.nextafter).
Case 1: m = 9, eta = .85, a/M <= 2/5 (this case is also proved by hand in the paper).
Case 2: m = 11, eta = .93, a/M <= 1/2; here the factor sin^2 in K is replaced by 1 where g < 0.
(J) is divided by x, so there is no singularity at x = 0. For x >= .85 the quotient Phi/(1-x) is the mean of t^2 g(t) over [x,1]. This function is increasing and
convex there, so the mean is at least the value at the midpoint and at most the mean of the values at the two ends.
The boxes are bisections of [0,1] x [0,1] x [0,sigma*] with common end points, so they cover everything. The two cases are proved if no box is left.
The logarithm of the library is widened by 1e-13 (relative). CONTROL: at a/M = .65 the program has to prove that case 1 is violated somewhere."""
import math,sys
na=math.nextafter; INF=math.inf
class I:
    __slots__=('a','b')
    def __init__(s,a,b=None): s.a=float(a); s.b=float(a if b is None else b)
    def __add__(s,o): o=o if isinstance(o,I) else I(o); return I(na(s.a+o.a,-INF),na(s.b+o.b,INF))
    __radd__=__add__
    def __neg__(s): return I(-s.b,-s.a)
    def __sub__(s,o): return s+(-(o if isinstance(o,I) else I(o)))
    def __rsub__(s,o): return (-s)+o
    def __mul__(s,o):
        o=o if isinstance(o,I) else I(o); p=(s.a*o.a,s.a*o.b,s.b*o.a,s.b*o.b); return I(na(min(p),-INF),na(max(p),INF))
    __rmul__=__mul__
    def inv(s):
        assert s.a>0 or s.b<0; return I(na(1/s.b,-INF),na(1/s.a,INF))
    def __truediv__(s,o): return s*(o if isinstance(o,I) else I(o)).inv()
def pw(x,n):
    lo=hi=1.0
    for _ in range(n): lo=max(0.,na(lo*x.a,-INF)); hi=na(hi*x.b,INF)
    return I(lo,hi)
def xlog(n,x):
    f=lambda t:0. if t<=0 else t**n*math.log(t)
    v=[f(x.a),f(x.b)]; c=math.exp(-1/n)
    if x.a<=c*(1+1e-12) and x.b>=c*(1-1e-12): v.append(-1/(n*math.e))
    return I(min(v)*(1+1e-13)-1e-300,min(0.,max(v)*(1-1e-13)))
def rat(p,q): return I(p)/I(q)
class Case:
    def __init__(s,m,eta,sig,full):
        s.m,s.full=m,full; s.eta=I(eta); s.sig=sig; s.js=[j for j in range(-3,m-6)]
        s.g1=sum((rat(1,j+4) for j in s.js),I(0)); s.gc=s.g1-sum((rat(1,j+1) for j in s.js if j!=-1),I(0))
    def x2g(s,x):
        r=s.gc*pw(x,2)+xlog(2,x)
        for j in s.js:
            if j!=-1: r=r+rat(1,j+1)*pw(x,j+3)
        return r
    def phix(s,x):
        r=-(s.gc*rat(1,3)*pw(x,2))-(xlog(2,x)*rat(1,3)-pw(x,2)*rat(1,9))
        for j in s.js:
            if j!=-1: r=r-rat(1,(j+1)*(j+4))*pw(x,j+3)
        return r
    def ev(s,x,S2,sg):
        m=s.m; one=I(1); S=sum((pw(x,j) for j in range(m-3)),I(0)); y=s.x2g(x)
        if x.a>=.85:
            mid=(1+x.a)/2; lo=s.x2g(I(na(mid,0),mid)).a; hi=((s.x2g(I(x.b))+s.g1)*.5).b if x.b<1 else s.g1.b
            quo=x/I(lo,hi)
        else:
            P=s.phix(x)
            if P.a<=0: return None
            quo=(one-x)/P
        C2=one-S2; b=sg*C2*pw(x,2); s1=one+sg; V=one+sg*pw(x,2)+sg*s1*S2*pw(x,3)/(one+b); W=V*V
        k=rat(99,8)*sg*s1*s1; ze=one+sg*pw(x,2)*rat(1,3); zx=rat(4,3)*sg*x*ze; ze=ze*ze
        th=(I(1) if y.b<=0 else (S2 if y.a>=0 else I(min(1.,S2.a),1.))) if s.full else S2
        Q1=quo*S*S; br=one-s.eta*(one+b)/(one-sg*x)
        T1=I(4)*k*th/(s.eta*W)*(pw(x,4)*ze*(6*y+S)+pw(x,5)*zx*y)
        eh=sg/V*(one+rat(1,2)*s1*S2*x*(I(3)+b)/((one+b)*(one+b)))
        Q2=3*pw(x,2)-m*pw(x,m-1)-y*pw(x,2)*S*quo
        return m*(m-3)*pw(x,m-3)+br*Q1-T1-4*eh*Q2, s.eta*rat(1,2)*S*quo-k*th*ze*pw(x,4)/W
    def run(s,nx=64,cap=300000):
        st=[(i/nx,(i+1)/nx,0.,1.,0.,s.sig,0) for i in range(nx)]; n=left=dep=0; first=[]
        while st:
            a,b,c,d,e,f,t=st.pop(); n+=1; r=s.ev(I(a,b),I(c,d),I(e,f))
            if r and r[0].a>=0 and r[1].a>=0: dep=max(dep,t); continue
            if t>=30 or n>cap:
                left+=1
                if len(first)<3: first.append((a,b,c,d,e,f))
                continue
            w=((b-a)*6,(d-c),(f-e)/s.sig*2); i=w.index(max(w))
            if i==0: h=(a+b)/2; st+=[(a,h,c,d,e,f,t+1),(h,b,c,d,e,f,t+1)]
            elif i==1: h=(c+d)/2; st+=[(a,b,c,h,e,f,t+1),(a,b,h,d,e,f,t+1)]
            else: h=(e+f)/2; st+=[(a,b,c,d,e,h,t+1),(a,b,c,d,h,f,t+1)]
        return n,left,dep,first
def sigma(ch):
    s=(1-math.sqrt(1-ch*ch))/ch; return s*s*(1+1e-12)
if __name__=='__main__':
    ok=True
    for m,eta,ch,full in ((9,.85,.4,False),(11,.93,.5,True)):
        C=Case(m,eta,sigma(ch),full)
        print('m',m,'a/M',ch,'J/x at S2=1:',[(x,round(C.ev(I(x),I(1.),I(C.sig))[0].a,4)) for x in (.3,.5,.6,.7,.8,.9,.999)])
        n,l,d,fi=C.run(); ok&=l==0; print('   boxes',n,'left',l,'depth',d,'proved' if l==0 else 'FAILED '+str(fi),flush=True)
    C=Case(9,.85,sigma(.65),False); v=[(x/100,C.ev(I(x/100),I(1.),I(C.sig))[0].b) for x in range(5,100,5)]; v=[t for t in v if t[1]<0]
    print('control a/M=.65: proved violations at x =',[t[0] for t in v]); ok&=len(v)>0
    print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); sys.exit(0 if ok else 1)
