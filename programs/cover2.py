"""Covering test for the lists of cells2.cpp, exact fractions only; no common code with cells2.cpp, cells.py or cover.py. Run after run_cells.sh second.
(1) the pieces of pieces_second.txt tile the whole region 0<=a/M<=23999/24000, 2/11<=kappa<=2 (kappa = M in units with field mass 1); (2) every log is from this source file, shows the controls 0 1 -1 and ends with RESULT ALL CLOSED;
(3) for every piece each point {K0<=kappa<=K1, 1-hi^2<=delta^2/kappa^2<=1-lo^2} lies in a listed rectangle; (4) the piece "neg" ends LEFT OPEN with a rectangle that was not closed at the smallest width.
CONTROLS: (3) fails when one rectangle of p01 is removed; (1) fails when one piece is removed. Exit code 1 if anything is open."""
import sys,time,hashlib
from fractions import Fraction as Q
t0=time.time(); H=hashlib.sha256(open('cells2.cpp','rb').read()).hexdigest()[:16]; P=[l.split() for l in open('pieces_second.txt') if l.strip()]; fr=lambda a:[Q(int(a[i]),int(a[i+1])) for i in (1,3,5,7)]; R=[(a[0],*fr(a)) for a in P if a[0]!='neg']
def finished(n):
    try: t=open('second/%s.log'%n).read().rstrip(); l=open('second/%s.txt'%n).read()
    except OSError: return False
    return t.endswith(('RESULT ALL CLOSED','RESULT LEFT OPEN')) and (n=='neg' or l.strip()!='')
miss=[a[0] for a in P if not finished(a[0])]
if miss: print('these pieces have no finished log or an empty list, run run_cells.sh second again:',*miss); print('RESULT OPEN'); sys.exit(1)
def tile(R):
    X=sorted({v for r in R for v in r[1:3]}); Y=sorted({v for r in R for v in r[3:5]}); miss=0
    for a,b in zip(X,X[1:]):
        for c,d in zip(Y,Y[1:]): miss+=not any(r[1]<=a and r[2]>=b and r[3]<=c and r[4]>=d for r in R)
    return X[0]==0 and X[-1]==Q(23999,24000) and Y[0]==Q(2,11) and Y[-1]==2 and miss==0
def load(n): return [tuple(Q(v) for v in z.split()[1:]) for z in open('second/%s.txt'%n)]
def cover(L,lo,hi,K0,K1):
    """number of cells of the region that no single rectangle contains and that no edge cuts"""
    rl,rh=1-hi*hi,1-lo*lo; d0,d1=min(r[2] for r in L),max(r[3] for r in L)
    if d0*d0>rl*K0*K0 or d1*d1<rh*K1*K1: return 1,0
    st=[(K0,K1,d0,d1,L)]; left=n=0
    while st:
        a,b,c,d,S=st.pop(); n+=1
        if d*d<rl*a*a or c*c>rh*b*b: continue
        S=[r for r in S if r[0]<b and r[1]>a and r[2]<d and r[3]>c]
        if any(r[0]<=a and r[1]>=b and r[2]<=c and r[3]>=d for r in S): continue
        e=[v for r in S for v in r[:2] if a<v<b]; f=[v for r in S for v in r[2:] if c<v<d]; we=wf=-1
        if e: v=min(e,key=lambda t:abs(2*t-a-b)); we=min(v-a,b-v)/(b-a)
        if f: u=min(f,key=lambda t:abs(2*t-c-d)); wf=min(u-c,d-u)/(d-c)
        if we<0 and wf<0: left+=1; continue
        if we>=wf: st+=[(a,v,c,d,S),(v,b,c,d,S)]
        else: st+=[(a,b,c,u,S),(a,b,u,d,S)]
    return left,n
def logok(n,a,want):
    t=open('second/%s.log'%n).read(); head='a/M in [%s/%s,%s/%s], kappa in [%s/%s,%s/%s]:'%tuple(a[1:9]); return 'source '+H in t and 'control index 0 1 -1 (0 1 -1) 1' in t and head in t and t.rstrip().endswith(want),t
ok=tile(R); print('(1) the pieces tile 0<=a/M<=23999/24000, 2/11<=kappa<=2:',ok); g=not any(tile(R[:i]+R[i+1:]) for i in range(len(R))); print('control, any one piece removed, is rejected:',g); ok&=g; tA=tB=0
for a in P:
    if a[0]=='neg': continue
    g,_=logok(a[0],a,'RESULT ALL CLOSED'); L=load(a[0]); l,n=cover(L,*fr(a)); k=[z[0] for z in open('second/%s.txt'%a[0])]; tA+=k.count('A'); tB+=k.count('B'); g=g and l==0; ok&=g
    print(a[0],'a/M %s/%s..%s/%s kappa %s/%s..%s/%s'%tuple(a[1:9]),'A',k.count('A'),'B',k.count('B'),'| cells',n,'left',l,'ok' if g else 'OPEN')
a=[x for x in P if x[0]=='neg'][0]; g,t=logok('neg',a,'RESULT LEFT OPEN'); g=g and 'smallest width 0,' not in t; ok&=g; print('(4) negative control ends LEFT OPEN, not only for time:',g)
L=load('p01'); c=cover(L[:len(L)//2]+L[len(L)//2+1:],Q(0),Q(99,100),Q(2,11),Q(2))[0]; print('control, one rectangle removed, left:',c); ok&=c>0
print('union: 0<=a/M<=23999/24000, 2/11<=kappa<=2; rectangles A %d, B %d, pieces %d; %.1fs'%(tA,tB,len(R),time.time()-t0)); print('RESULT ALL CHECKS PASSED' if ok else 'RESULT OPEN'); sys.exit(0 if ok else 1)
