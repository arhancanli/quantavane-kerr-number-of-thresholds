"""Second program for the signs of Theorem 5(b), without common code and with another method. Ball arithmetic with 100 bits, Python 3 with python-flint (Arb).

Units m = 1; M, r, a, chi = a/M, delta, N = nu_0(a)+2, A = calA, B = calB as in the paper.
Angular part. x = y^2, H = N+g x, g = a^2, K = 2N+6g:  tau_x = psi/2,  2x(1-x)H psi_x = (H^2-K)tau+[(1-x)(H+2gx)+4xH]psi. The power series at x = 0 and the one at x = 1 that is regular there meet at
 x = 1/2. A change of sign of their determinant between N-10^-11 and N+10^-11 encloses nu_0(a)+2, the only root with N-2 > max(-2,2a-6). Bounds for the rest of the series by induction.
Radial part. w = r-r_+, Delta = w(w+2delta). Chart 2: (u,v) = (P,L), P = Delta^2 F, L = J/A:  P' = Delta A L,  L' = -[4 Delta B'+A(N-r^2)]P/(A Delta)^2.
 Chart 1: (u,v) = (P/B,T): (P/B)' = Delta A T/B^2, T' = r B (P/B)/Delta^2. From 2 to 1: T = B L-B'P/(A Delta), determinant +1.
 In both charts u' = p v, v' = q u, and the angle of (u,v) rises with q and falls with p. On each short interval p and q are replaced by constants (q largest, p smallest) for an upper and
 (q smallest, p largest) for a lower vector, and the equation with constants is solved exactly. The true direction lies between the two vectors.
 Start at w_0 = 2delta/10^4: P/L in [(1-s)A_1 I,(1+s)A_2 I], I = delta w_0^2+w_0^3/3, A_1 <= A <= A_2 on [0,w_0], with a proved s < 1/100.
End: at a point with A > 0, B > 0, 3r^2 > N both vectors have T and F of one common sign.
Limits, fixed before the first run: every sign is decided and they alternate. Controls: a change of sign for a/M = 0 in [.43,.446] and for a/M = 4/5 in [.66,.68]; with N+.05 none in [.66,.68].
The first version stopped with an error after the controls, because its bound for the angular series was too weak for a near 2.4. The ratio in this bound was changed from 9/5 to 19/10, no limit was changed."""
import sys
from flint import arb, fmpq, ctx
ctx.prec=100
def R(s): return arb(fmpq(*map(int,s.split('/')))) if '/' in s else arb(int(s))
def series(N,g,at1,n0=300):
    """value (tau,psi) at z=1/2 with tail"""
    K=2*N+6*g; M=N+g; r=R('19/10') if at1 else R('3/2'); t=[arb(1)]; p=[]; O=arb(0)
    for n in range(n0+1):
        t1,t2=(t[n-1] if n>0 else O),(t[n-2] if n>1 else O); p1,p2=(p[n-1] if n>0 else O),(p[n-2] if n>1 else O)
        if at1: p.append((-(M*M-K)*t[n]+2*M*g*t1-g*g*t2+(2*(M+g)*(n-1)+3*M+2*g)*p1-g*(2*n-3)*p2)/(M*(2*n+4))); t.append(-p[n]/(2*(n+1)))
        else: p.append(((N*N-K)*t[n]+2*N*g*t1+g*g*t2+(3*(g+N)-2*(g-N)*(n-1))*p1+g*(2*n-3)*p2)/(N*(2*n-1))); t.append(p[n]/(2*(n+1)))
    q=abs(t[n0+1])/r**(n0+1)
    for k in (n0-1,n0): q=q+(abs(t[k])+abs(p[k]))/r**k                           # sum >= maximum
    q=arb(q.upper()); n=n0+1
    if at1: cond=(abs(M*M-K)+2*M*g/r+g*g/r**2)/(M*(2*n+4))+(M+g)/(M*r)+g/(M*r**2)
    else: cond=(abs(N*N-K)+2*N*g/r+g*g/r**2)/(N*(2*n-1))+(3*(g+N)+2*abs(g-N)*(n-1))/(N*(2*n-1)*r)+g/(N*r**2)
    assert cond<1, 'angular tail'
    e=arb((q*(r/2)**(n0+1)/(1-r/2)).upper())
    def f(L):
        s=arb(0)
        for v in reversed(L[:n0+1]): s=s/2+v
        return s+arb(0,e)
    return f(t),f(p)
def det(N,g):
    a,b=series(N,g,False); c,d=series(N,g,True); return a*d-b*c
def angular(c):
    if c==0: return arb(2)
    g=c*c; f=float(c.mid()); lo=arb(2+max(f*f*(22/3-.8*f*f)/(2+4*f*f),(-f*f/3-.25*(2+f*f/5)+2*2**.5*f)/1.25)); hi=arb(2+4*f); s=det(lo,g).mid()>0
    for _ in range(46):
        m=((lo+hi)/2).mid()
        if (det(m,g).mid()>0)==s: lo=m
        else: hi=m
    m=((lo+hi)/2).mid(); e=arb(10)**-11; l,u=(m-e).mid(),(m+e).mid(); dl,du=det(l,g),det(u,g)
    assert (dl>0 and du<0) or (dl<0 and du>0), 'angular sign'
    assert l-2>-2 and l-2>-6+2*c, 'angular branch'
    return arb((l+u)/2,(u-l)/2)
HUN,TEN,KC,KS=R('1/100'),R('1/10'),R('1/39000'),R('1/350000')
def step(z,a,b,l):
    q=a*b*l*l; assert abs(q)<HUN, 'step'
    q4=q*q*q*q; C=1+q*(1+q*(1+q/30)/12)/2+arb(0,q4*KC); S=l*(1+q*(1+q*(1+q/42)/20)/6+arb(0,q4*KS))
    u,v=z; return C*u+a*S*v, b*S*u+C*v
def radial(kap,c,N,m):
    dl=(kap*kap-c*c).sqrt(); d2=2*dl; xp=kap+dl; k2=2*kap; cA=2*N+6*c*c; one=arb(1)
    def AB(x): y=x*x-N; return y*y+4*k2*x-cA, x*y+k2, 3*x*x-N
    w=(d2/10000).mid(); X=xp+arb(w/2,w/2); Ab=AB(X)[0]; A1,A2=arb(Ab.lower()),arb(Ab.upper()); assert A1>0,'start'
    Db=arb((w*(w+d2)).upper()); Cs=arb((4*Db*abs(3*X*X-N)+A2*abs(N-X*X)).upper()); e=HUN; r=Cs*(1+e)**2*A2**2*w/(4*A1**3*d2); assert r<e,'bootstrap'
    I=d2*w*w/2+w**3/3; lo=(arb(((1+r)*A2*I).upper()),one); up=(arb(((1-r)*A1*I).lower()),one); ch=2; fac=1+one/m; n=0; sw=0
    while True:
        x=xp+w; A,B,Bp=AB(x); fa,fb=abs(float(A.mid())),abs(float(B.mid())); want=2 if (fa>.5 or fb<.2) else 1
        if want!=ch:
            D=w*(w+d2); sw+=1
            if want==1: lo,up=[(z[0]/B,B*z[1]-Bp*z[0]/(A*D)) for z in (lo,up)]
            else: lo,up=[(z[0]*B,z[1]/B+Bp*z[0]/(A*D)) for z in (lo,up)]
            ch=want
        if n%8==0 and Bp>0 and A>0 and B>0:                       # Bp = 3r^2-N
            D=w*(w+d2); q=[lo,up] if ch==1 else [(z[0]/B,B*z[1]-Bp*z[0]/(A*D)) for z in (lo,up)]
            for s in (1,-1):
                if all(s*t>0 for z in q for t in z): return s,(n,sw,round(float(x.mid()),2))
        if float(x.mid())>30: return None,'undecided'
        w1=(w*fac).mid(); l=w1-w; W=arb((w+w1)/2,l/2); x=xp+W; D=W*(W+d2); A,B,Bp=AB(x)
        if ch==2: a=D*A; t=A*D; b=-(4*D*Bp+A*(N-x*x))/(t*t); s=arb((abs(a)*w).mid())
        else: a=D*A/(B*B); b=x*B/(D*D); s=arb((1/(abs(b)*w)).mid())
        assert abs(b)*s*l<TEN and abs(a)*l<s*TEN, 'speed x=%.3f'%float(x.mid())
        assert lo[0]*up[1]-lo[1]*up[0]>0 and lo[0]*up[0]+s*s*lo[1]*up[1]>0, 'cone x=%.3f'%float(x.mid())
        lo,up=step(lo,arb(a.upper()),arb(b.lower()),l),step(up,arb(a.lower()),arb(b.upper()),l); w=w1; n+=1
def sign(chi,k,m,add=None):
    kap=R(k); c=chi*kap; N=angular(c); N1=N if add is None else N+add
    try: s,i=radial(kap,c,N1,m)
    except AssertionError as ex: s,i=None,'assertion '+str(ex)
    return s,N,i
CTRL=[('0',('43/100','446/1000'),None,True),('4/5',('66/100','68/100'),None,True),('4/5',('66/100','68/100'),R('1/20'),False)]
CASES=[('1/100000000',[(k,2000) for k in ('19/50','3/5','6/5','37/20','11/5','49/20')]),('3/100000',[('3/5',2000),('1',3000),('17/10',2000),('12/5',2000)]),
       ('1/1000000',[('21/50',2000),('6/5',2000),('41/20',2000),('12/5',2000)]),('1/25000',[('4/5',2000),('39/40',10000),('3/2',2000),('12/5',2000)])]
if __name__=='__main__':
    good=True
    for chi,(l,r),add,want in CTRL:
        o=[sign(R(chi),k,4000,add) for k in (l,r)]; s=[q[0] for q in o]; g=None not in s and (s[0]!=s[1])==want; good&=g
        print('CONTROL a/M=%s%s, mM=%s and %s: signs %s, %s'%(chi,'' if add is None else ', N+.05',l,r,s,('ok' if want else 'no change, the wrong value is rejected') if g else 'FAILED '+str([q[2] for q in o])),flush=True)
    for d,ks in CASES:
        o=[sign(1-R(d),k,m) for k,m in ks]; s=[q[0] for q in o]; g=None not in s and all(s[i]==-s[i+1] for i in range(len(s)-1)); good&=g
        print('1-a/M=%s, mM=%s: signs %s: %s'%(d,', '.join(k for k,_ in ks),s,'at least %d thresholds'%(len(s)-1) if g else 'FAILED'),flush=True)
        for (k,m),q in zip(ks,o): print('    mM=%s: nu_0 = %s, (steps, changes of chart, last r) = %s'%(k,(q[1]-2).str(10,radius=False),q[2]),flush=True)
    print('RESULT ALL CHECKS PASSED' if good else 'RESULT FAILED'); sys.exit(0 if good else 1)
