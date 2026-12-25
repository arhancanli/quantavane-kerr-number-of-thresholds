"""Theorem 5(a), (c): the inequalities behind the statements for all spins. Ball arithmetic, Python 3 with NumPy and python-flint (Arb).

Units m = 1. a is fixed, so N = nu_0(a)+2 is one number; mu = delta^2 = M^2-a^2 runs through an interval that begins at 0; r = M+z, Delta = z^2-mu, b = -calB = N r-r^3-2M, calA = (r^2-N)^2+8Mr-2N-6a^2.
Q = r calA/b-9/4+2z(1/r+b'/b)-Delta[3/(4r^2)+3b'^2/(4b^2)+3r/b+b'/(2rb)]   (the function Q of the paper).
(1) LEFT, a = 1/10, 0 <= mu <= 10^-6: r^2 b^2 Q < 0 for all z >= 0 with b >= 0. So T has no zero with calB < 0. CONTROL: at a = 1 this test has to fail.
(2) MIDDLE, a = 39/40, 0 <= mu <= mu_0, mu_0 = a^2(1/chi_0^2-1), chi_0 = 1-1/25000 (this is 0 <= 1-a/M <= 1/25000), z_0 = 1/10:
  (2a) z max(0,Q_z)/2+z^2 max(0,Q_mu) < 3/4 for 0 <= z <= z_0. So at z_0 the regular solution for mu < mu_0 has turned at least as far as the one for mu_0.
  (2b) at mu_0 the regular solution has F > 0, T < 0 at z_0.
  (2c) from z_0 on: G = Delta^2 F, L = J/calA, G' = Delta calA L, L' = -w G, w = 4calB'/(calA^2 Delta)+(N-r^2)/(calA Delta^2). On short intervals Delta calA and w are replaced by lower bounds for all mu in a box.
   This slowest solution has two changes of sign of G, and calA > 0 on the way. The boxes have common end points and cover [0,mu_0].
(3) THROAT, a = 3/2, 0 <= mu <= 2.5*10^-7: Q >= q_1^2, q_1 = .8884, for 0 <= z <= 1/20; calA > 0 for 0 <= z <= 3/5 and 8Mr > 2N+6a^2 beyond. CONTROL: with N-1 in place of N the bound has to fail.
 The constants: with L = ln(1/(1-chi)) and 1-chi <= 5.5*10^-8, (2 q_1/pi)(L/2+ln(1/10)-ln(3/2)-ln(2)/2-10^-3)-7/2 >= .282 L-5.24, and .28 L-5.3 < 0 at 1-chi = 5.5*10^-8.
Every inequality is a comparison of balls or of bounds taken from balls. Rounded numbers only choose points of subdivision, a common positive factor in (2c), and what is printed."""
import sys
from flint import arb,arb_series,ctx
from explicit_spins import Q as R, nu0, regular
ZERO=arb(0)
def box(a,b): return (a+b)/2+arb(0,((b-a)/2).upper())
def parts(z,mu,a,N):
    M=(a*a+mu).sqrt(); r=M+z; y=r*r-N; return r,N*r-r*r*r-2*M,N-3*r*r,y*y+8*M*r-2*N-6*a*a,z*z-mu          # r, b, b', calA, Delta
def pot(z,mu,a,N):
    r,b,b1,A,D=parts(z,mu,a,N); l=b1/b; return r*A/b-R('9/4')+2*z*(1/r+l)-D*(R('3/4')/(r*r)+R('3/4')*l*l+3*r/b+l/(2*r))
def left(a,N,mu,zmax=R('2')):
    """r^2 b^2 Q < 0 for 0 <= z <= z_B; returns success and the number of boxes"""
    st=[(ZERO,zmax)]; n=0
    while st:
        p,q=st.pop(); z=box(p,q); n+=1; r,b,b1,A,_=parts(z,mu,a,N)
        if b<0: continue                                         # behind the zero of calB
        lo=(p*p-mu.upper()).lower(); D=box(lo if lo>0 else ZERO,q*q)                                       # Delta >= 0
        if r**3*A*b-R('9/4')*r*r*b*b+2*z*(r*b*b+r*r*b*b1)-D*(R('3/4')*b*b+R('3/4')*r*r*b1*b1+3*r**3*b+r*b*b1/2)<0: continue
        if n>20000 or float((q-p).mid())<1e-9: return False,n
        m=((p+q)/2).mid(); st+=[(m,q),(p,m)]
    return True,n
def slope(z0,mu,a,N,n=400):
    """largest value of the left side of (2a)"""
    ctx.cap=2; big=ZERO; pos=lambda v: arb(v.upper()) if not v<=0 else ZERO
    for i in range(n):
        z=box(z0*i/n,z0*(i+1)/n); v=arb((z*pos(pot(arb_series([z,1]),mu,a,N)[1])/2+z*z*pos(pot(z,arb_series([mu,1]),a,N)[1])).upper())
        if not v<=big: big=v
        if not v<100: return arb(100)
    return big
def outer(a,N,mu,z0,s0,steps=60000,zend=R('5')):
    """changes of sign of G for the slowest solution, for all mu in the ball"""
    r,b,b1,A,D=parts(z0,mu,a,N); q=D.sqrt(); rate=s0/q+(1/r+b1/b)/2-R('3/2')*z0/D; F=-rate/r; G=D*D*F; L=(-1-D*b1*F/A)/(-b)      # rate = T'/T, T = -1
    if not (G>0 and A>0 and b>0): return []
    g=arb(1); k=arb((L/G).upper()); out=[]; sg=1; lr=(zend/z0).log()/steps; z=z0
    for i in range(steps):
        zn=(z0*(lr*(i+1)).exp()).mid(); r,b,b1,A,D=parts(box(z,zn),mu,a,N)
        if not A>0: return []
        p=arb((D*A).lower()); w=arb((-4*b1/(D*A*A)+(N-r*r)/(D*D*A)).lower()); h=zn-z; t=p*w*h*h
        if not (abs(t)<R('1/10') and p>0): return []
        e=arb(0,(abs(t)**4).upper()); c=1-t/2+t*t/24-t**3/720+e; s=1-t/6+t*t/120-t**3/5040+e              # cos(sqrt t), sin(sqrt t)/sqrt t
        g,k=c*g+p*h*s*k,-w*h*s*g+c*k; m=(abs(g)+abs(k)).mid(); g=g/m; k=k/m; z=zn
        if (g<0 and sg>0) or (g>0 and sg<0): sg=-sg; out.append(float(z))
        if len(out)==2: return out
    return out
if __name__=='__main__':
    good=True; nu={}
    def say(g,text):
        global good
        good&=bool(g); print(text+(': ok' if g else ': FAILED'),flush=True)
    for s in ('1/10','39/40','1','3/2'):
        nu[s],eps=nu0(R(s)); print('nu_0(%s) = %s, error below %.0e'%(s,nu[s].str(15,radius=False),1.1*float(eps)+1e-99))
    mu=box(ZERO,R('1/1000000')); ok,n=left(R('1/10'),nu['1/10']+2,mu); say(ok,'(1) a=1/10: Q < 0 where calB < 0, %d boxes'%n)
    ok,n=left(R('1'),nu['1']+2,mu); say(not ok,'CONTROL a=1: the test of (1) does not hold')
    a,N,chi,z0=R('39/40'),nu['39/40']+2,1-R('1/25000'),R('1/10'); mu0=a*a*(1/(chi*chi)-1); mb=box(ZERO,mu0)
    v=slope(z0,mb,a,N); say(v<R('3/4'),'(2a) largest value %.4f, needed < .75'%float(v))
    M=(a*a+mu0).sqrt(); s=regular(M,mu0.sqrt(),N); w,r,F,J,T=next(s); end=M+z0
    while True:
        if r+(w/8).mid()>end: w,r,F,J,T=s.send(end-r); break
        w,r,F,J,T=s.send(None)
    say(F>0 and T<0,'(2b) F > 0 and T < 0 at z_0, relative error %.0e'%float(abs(F).rad()/abs(F).mid()))
    r,b,b1,A,D=parts(z0,mu0,a,N); s0=D.sqrt()*(r*F/T-(1/r+b1/b)/2)+R('3/2')*z0/D.sqrt(); nb=6       # v_eta/v at z_0
    for i in range(nb):
        o=outer(a,N,box(mu0*i/nb,mu0*(i+1)/nb),z0,s0); say(len(o)==2,'(2c) box %d of %d: G changes sign before z = %s'%(i+1,nb,', '.join('%.3f'%(x+.0005) for x in o)))
    a,N,q1=R('3/2'),nu['3/2']+2,R('8884/10000'); mb=box(ZERO,R('1/4000000')); n=600
    low=lambda NN: all(pot(box(R('1/20')*i/n,R('1/20')*(i+1)/n),mb,a,NN)>=q1*q1 for i in range(n))
    say(low(N),'(3) Q >= q_1^2 on 0 <= z <= 1/20'); say(not low(N-1),'CONTROL N-1: the bound of (3) does not hold')
    M=(a*a+mb).sqrt(); say(all(parts(box(R('3/5')*i/n,R('3/5')*(i+1)/n),mb,a,N)[3]>1 for i in range(n)) and 8*M*(M+R('3/5'))>2*N+6*a*a,'(3) calA > 1 on 0 <= z <= 3/5, and positive beyond')
    x=2*q1/arb.pi(); c=x*(R('1/10').log()-R('3/2').log()-arb(2).log()/2-R('1/1000'))-R('7/2'); L=(R('10000000000')/550).log()
    say(x/2>R('282/1000') and c>-R('524/100') and R('28/100')*L-R('53/10')<0 and 2*a*a*R('55/1000000000')<R('1/4000000')*R('999/1000'),'(3) the constants: slope %.4f, constant %.4f'%(float(x/2),float(c)))
    print('RESULT ALL CHECKS PASSED' if good else 'RESULT FAILED'); sys.exit(0 if good else 1)
