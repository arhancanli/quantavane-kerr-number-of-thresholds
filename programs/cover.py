"""Covering test for the lists of cells.py, exact fractions only; no common code with cells.py. Run after run_cells.sh first.
For every piece of pieces_first.txt the region is KLO<=kappa<=KHI, 1-hi^2 <= delta^2/kappa^2 <= 1-lo^2 (kappa = M in units with field mass 1). A cell is accepted if it has no point of the region or if ONE listed rectangle contains it;
otherwise it is cut along an edge of a listed rectangle inside it. Tests: the pieces fit together and give 0<=a/M<=23999/24000, 2/11<=kappa<=2; every log has its controls and ends with RESULT ALL CLOSED; no cell is left;
known thresholds (floating point) lie in rectangles of type A, a point below the smallest threshold in type B; the piece "neg" ends LEFT OPEN. CONTROL: with one rectangle removed the test must fail. Exit code 1 if anything is open."""
import sys,time
from fractions import Fraction as Q
t0=time.time(); W='first'; P=[l.split() for l in open('pieces_first.txt') if l.strip()]
RUNS=[(a[0],)+tuple(Q(int(a[i]),int(a[i+1])) for i in (1,3,5,7)) for a in P if a[0]!='neg']
def finished(n):
    try: t=open(W+'/'+n+'.log').read().rstrip(); l=open(W+'/'+n+'.txt').read()
    except OSError: return False
    return t.endswith(('RESULT ALL CLOSED','RESULT LEFT OPEN')) and (n=='neg' or l.strip()!='')
miss=[a[0] for a in P if not finished(a[0])]
if miss: print('these pieces have no finished log or an empty list, run run_cells.sh first again:',*miss); print('RESULT FAILED'); sys.exit(1)
def load(f):
    o=[]
    for z in open(W+'/'+f+'.txt'):
        a=z.split(); o.append((a[0],)+tuple(Q(v) for v in a[1:]))
    return o
def log(f): return open(W+'/'+f+'.log').read()
def cover(L,lo,hi,K0,K1):
    rl,rh=1-hi*hi,1-lo*lo; cells=[((K0,K1,min(r[3] for r in L),max(r[4] for r in L)),L)]; left=0; n=0
    D0,D1=cells[0][0][2:]
    if D0*D0>rl*K0*K0 or D1*D1<rh*K1*K1: return 1,0                                      # the list does not reach the edges of the region
    while cells:
        (a,b,c,d),S=cells.pop(); n+=1
        if d*d<rl*a*a or c*c>rh*b*b: continue
        S=[r for r in S if r[1]<b and r[2]>a and r[3]<d and r[4]>c]
        if any(r[1]<=a and r[2]>=b and r[3]<=c and r[4]>=d for r in S): continue
        cut=None
        E1=[v for r in S for v in r[1:3] if a<v<b]; E2=[v for r in S for v in r[3:5] if c<v<d]
        if E1: m=(a+b)/2; v=min(E1,key=lambda t:abs(t-m)); w1=min(v-a,b-v)/(b-a)
        if E2: m=(c+d)/2; u=min(E2,key=lambda t:abs(t-m)); w2=min(u-c,d-u)/(d-c)
        if not E1 and not E2: left+=1; continue
        if E1 and (not E2 or w1>=w2): cells+=[((a,v,c,d),S),((v,b,c,d),S)]
        else: cells+=[((a,b,c,u),S),((a,b,u,d),S)]
    return left,n
strips={}
for f,lo,hi,a,b in RUNS: strips.setdefault((lo,hi),[]).append((a,b))
S=sorted(strips); ok=S[0][0]==0 and S[-1][1]==1-Q(1,24000) and all(u[1]==v[0] for u,v in zip(S,S[1:]))
for v in strips.values(): v.sort(); ok&=v[0][0]==Q(2,11) and v[-1][1]==2 and all(u[1]==w[0] for u,w in zip(v,v[1:]))
print('the pieces fit together, 0<=a/M<=23999/24000, 2/11<=kappa<=2:',ok); tA=tB=0
for f,lo,hi,a,b in RUNS:
    L=load(f); l,n=cover(L,lo,hi,a,b); t=log(f); c=t.count(' True')==4 and ' False' not in t and t.rstrip().endswith('RESULT ALL CLOSED') and 'a/M in [%s,%s], kappa in [%s,%s]:'%(lo,hi,a,b) in t; g=l==0 and c; ok&=g
    nA=sum(r[0]=='A' for r in L); nB=len(L)-nA; tA+=nA; tB+=nB; print(f,'a/M %s..%s kappa %s..%s'%(lo,hi,a,b),'rectangles A',nA,'B',nB,'| cells',n,'left',l,'log',c,'%.1fs'%(time.time()-t0),flush=True)
def typ(ch,k):
    d=k*(1-ch*ch)**.5; return {r[0] for f,lo,hi,a,b in RUNS if lo<=ch<=hi and a<=k<=b for r in load(f) if r[1]<=k<=r[2] and r[3]<=d<=r[4]}
for ch,k in ((.2,.44632),(.5,.49815),(.8,.67025),(.95,1.01615),(.995,1.56726),(.999,1.83597)): p=typ(ch,k); g=p=={'A'}; ok&=g; print('threshold at a/M',ch,'lies in type',sorted(p),g)
p=typ(.5,.1819); g=p=={'B'}; ok&=g; print('type at a/M=.5, kappa=.1819:',sorted(p),g)
t=log('neg'); g=t.rstrip().endswith('RESULT LEFT OPEN') and 'smallest width 0,' not in t and t.count(' True')==4; ok&=g; print('negative control ends LEFT OPEN, not only for time:',g)
f,lo,hi,a,b=RUNS[0]; L=load(f); K=[r for r in L if r[0]=='B']; c=cover([r for r in L if r is not K[len(K)//2]],lo,hi,a,b)[0]; print('control, one rectangle removed, left:',c); ok&=c>0
print('union: 0<=a/M<=23999/24000, 2/11<=kappa<=2; rectangles A %d, B %d, pieces %d; %.1fs'%(tA,tB,len(RUNS),time.time()-t0)); print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); sys.exit(0 if ok else 1)
