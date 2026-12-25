"""Third checker: pure Python integers in fixed point with 240 fractional bits (no floating point, no numpy in the arithmetic; rounding errors are about 1e-70 against pivots and margins far above 1e-12).
Definiteness and minima come from plain Gaussian elimination (LDL' without pivoting): signs of the pivots, value of the Schur complement. It walks the tree itself.
"""
import sys,time,os,hashlib
from mpmath import mp
from fractions import Fraction as Fr
from math import isqrt,inf,nextafter
mp.prec=300;S=240;ONE=1<<S;M,N,NL,NC,K,KC,JI,HF=160,80,49,480,48,60,40,81
fx=lambda x:int(mp.floor(mp.mpf(x)*ONE+.5));mul=lambda a,b:(a*b)>>S;fr=lambda x:(lambda q:(q.numerator<<S)//q.denominator)(Fr(x))
SN=[mp.sin(mp.pi*i/1920) for i in range(3840)];sn=lambda i:SN[i%3840];cs=lambda i:SN[(i+960)%3840];h=mp.mpf(1)/480;W_={}
COSI=[[fx(h if k==0 else 2*(sn(2*k*(c+1))-sn(2*k*c))/(mp.pi*k)) for c in range(NC)] for k in range(2*N+1)]
SINI=[[fx(2*(cs(2*l*c)-cs(2*l*(c+1)))/(mp.pi*l)) for c in range(NC)] for l in range(1,N+1)]
CL=[[fx((mp.sin(mp.pi*l/320)/(mp.pi*l/320))**2*cs(12*l*j)) for j in range(M)] for l in range(1,M+1)]
def cdfp(n12):      # tent cdf on the cell whose left end is z=n12/12, as a polynomial in x=z-n12/12 (z runs over [n12/12, n12/12+1/6]); exact rationals
    a=Fr(n12,12)
    if a<=-1 and a+Fr(1,6)<=-1: return (Fr(0),Fr(0),Fr(0))
    if a>=1: return (Fr(1),Fr(0),Fr(0))
    return ((1+a)**2/2,1+a,Fr(1,2)) if a<0 else (1-(1-a)**2/2,1-a,Fr(-1,2))
def wpoly(q,c):     # W_q on cell c as polynomial in y=t-c/480: z=80(t-s_q), and z'=-80(t+s_q) which runs backwards
    p=cdfp(2*c-12*(80-q));A=[p[0],80*p[1],6400*p[2]]
    if q==0: return tuple(2*v for v in A)
    r=cdfp(-2*c-2-12*(80-q));d=Fr(1,6);B=[r[0]+r[1]*d+r[2]*d*d,-80*(r[1]+2*r[2]*d),6400*r[2]];return tuple(a-b for a,b in zip(A,B))
WP=[[wpoly(q,c) for c in range(NC)] for q in range(HF)];CONST=[[p[1]==0 and p[2]==0 for p in r] for r in WP]
def sint(p,l,c):    # integral over the cell of p(y) sin(pi l t/2), by parts
    w=mp.pi*l/2;f=lambda y:p[0]+p[1]*y+p[2]*y*y;d=lambda y:p[1]+2*p[2]*y;r=lambda q:mp.mpf(q.numerator)/q.denominator;H=Fr(1,480);S1,S0,C1,C0=sn(2*l*(c+1)),sn(2*l*c),cs(2*l*(c+1)),cs(2*l*c)
    return fx((-r(f(H))*C1+r(f(Fr(0)))*C0)/w+(r(d(H))*S1-r(d(Fr(0)))*S0)/w**2+2*r(p[2])*(C1-C0)/w**3)
TS={(q,c):[sint(WP[q][c],l,c) for l in range(1,N+1)] for q in range(HF) for c in range(NC) if not CONST[q][c]}
def pint(p,q): H=Fr(1,480);return fr(sum(p[i]*q[j]*H**(i+j+1)/(i+j+1) for i in range(3) for j in range(3)))
TW={(q,r,c):pint(WP[q][c],WP[r][c]) for q in range(HF) for r in range(q,HF) for c in range(NC) if (not CONST[q][c] or not CONST[r][c]) and WP[q][c]!=(0,0,0) and WP[r][c]!=(0,0,0)}
HH=fr(Fr(1,480))
def prep(y,dl):
    y=[Fr(float(v)) for v in y];ka=[fr(max(v,0)) for v in y[:M]];la=y[M:M+NL];g=[];li=0
    for c in range(NC): i=c//10;w=Fr(2*(c%10)+1,20);v=fr(max((la[i]+Fr(dl))*(1-w)+(la[i+1]+Fr(dl))*w,Fr(1,10**7)));g.append((ONE<<S)//v);li+=v
    sm=[fr(max(v,0)) for v in y[M+NL:M+NL+K]];ta=[max(v,0) for v in y[M+NL+K:M+NL+K+KC]];c=[sum(mul(k,x) for k,x in zip(ka,r)) for r in CL];mu=[fr(max(v,0)) for v in y[M+NL+K+KC:M+NL+K+KC+2]]
    for l in range(1,M+1): r=Fr(l,2*M-l)**2 if l<=N else 1;mu[l%2]=max(mu[l%2],mul(2*c[l-1],fr(r))+2)
    return ka,g,li//NC,sm,ta,mu,[mu[l%2]-2*c[l-1] for l in range(1,N+1)],[sum(mul(a,b) for a,b in zip(g,r)) for r in COSI]
def eliminate(A,n,D):
    """A: symmetric (n+k) matrix whose first n rows are H (lower triangle); returns the number of negative pivots and overwrites the trailing block with its Schur complement"""
    neg=0;m=len(A)
    for k in range(n):
        d=A[k][k]
        if abs(d)<ONE>>60: return None
        neg+=d<0;rows=[(i,(A[i][k]<<S)//d) for i in range(k+1,m) if A[i][k]]
        col=[A[i][k] if i>k else 0 for i in range(m)]
        for i,f in rows:
            Ai=A[i]
            for j in range(k+1,i+1):
                if col[j]: Ai[j]-=(f*col[j])>>S
    return neg
def even(lo,up,ct,P,T):
    ka,g,li,sm,ta,mu,d,m=P;nb=N+JI;G=[[0]*nb for _ in range(nb)];v0=m[1:N+1]+[0]*JI
    for a in range(N):
        for b in range(N): G[a][b]=(m[abs(a-b)]+m[a+b+2])//2
    for i in range(JI):
        cc=range((JI-1-i)*12,(JI-i)*12);s=sum(mul(g[c],HH) for c in cc);v0[N+i]=s;G[N+i][N+i]=s
        for a in range(N): G[a][N+i]=G[N+i][a]=sum(mul(g[c],COSI[a+1][c]) for c in cc)
    G=[[G[a][b]-(v0[a]*v0[b])//m[0] for b in range(nb)] for a in range(nb)];T=Fr(T);lo=[Fr(float(v)) for v in lo];up=[Fr(float(v)) for v in up];L=[2,1]+list(range(3,49))
    k=sum(mul(ka[j],fr((Fr(479,960) if j==0 else Fr(M-j,2*M))-T)) for j in range(M))-li//4-(mu[0]+mu[1])//8;F=[{l:Fr(1)} for l in range(N)];D=list(d);Li=[0]*N
    for i in range(K): l=L[i]-1;D[l]+=4*sm[i];Li[l]=-mul(2*sm[i],fr(lo[i]+up[i]));k+=mul(sm[i],fr(lo[i]*up[i]))
    def side(i):
        if i<2*K: e=i%K;s=1 if i<K else -1;c=(lo[e]+up[e])/2;w=(up[e]-lo[e])/2;return L[e]-1,2*s/w,1-s*c/w
        e=i-2*K;return N+e%JI,Fr(2*JI if e<JI else -2*JI),Fr(1)
    for r in range(KC):
        t=ta[r]*Fr(9,10000)
        if fr(t)<ONE>>80: continue
        (a,x,p),(b,z,q)=side(int(ct[r][0])),side(int(ct[r][1]))
        for s in (1,-1):
            f={a:x/2};f[b]=f.get(b,0)+s*z/2;be=(p+s*q)/2;F.append(f);D.append(fr(-s*t));Li.append(fr(-2*s*t*be));k+=fr(-s*t*be*be)
    n=len(D);D=[v if abs(v)>=ONE//10**10 else -ONE//10**10 for v in D];FF=[[(a,fr(c)) for a,c in f.items()] for f in F];A=[]
    for i in range(n): A.append([sum(mul(mul(x,z),G[a][b]) for a,x in FF[i] for b,z in FF[j]) for j in range(i+1)])
    for i in range(n): A[i][i]+=(ONE<<S)//D[i];k-=((Li[i]*Li[i])//D[i])//4
    A.append([(Li[i]<<S)//D[i] for i in range(n)]+[0]);neg=eliminate(A,n,D)       # Schur complement = -x'H^{-1}x
    if neg is None or neg!=sum(v<0 for v in D): return None
    return k-A[n][n]//4
def gram(P):
    ka,g,li,sm,ta,mu,d,m=P;A=[[(m[a-b]-m[a+b+2])//2 for b in range(a+1)] for a in range(N)];SS=[[0]*(NC+1) for _ in range(N)]
    for l in range(N):
        for c in range(NC-1,-1,-1): SS[l][c]=SS[l][c+1]+mul(g[c],SINI[l][c])
    G0=[0]*(NC+1)
    for c in range(NC-1,-1,-1): G0[c]=G0[c+1]+mul(g[c],HH)
    ones=[[c for c in range(NC) if CONST[q][c] and WP[q][c][0]!=0] for q in range(HF)];one=[WP[q][o[0]][0] if o else 0 for q,o in enumerate(ones)];st=[o[0] if o else NC for o in ones]
    assert all(o==list(range(s,NC)) and v in (0,1) for o,s,v in zip(ones,st,one)) or all(all(WP[q][c][0]==1 for c in ones[q]) for q in range(HF))
    var=[[c for c in range(NC) if not CONST[q][c]] for q in range(HF)]
    for q in range(HF): A.append([SS[l][st[q]]+sum(mul(g[c],TS[q,c][l]) for c in var[q]) for l in range(N)]+[0]*(q+1))
    for q in range(HF):
        for r in range(q,HF):
            s0=max(st[q],st[r]);cc=set(var[q])|set(var[r]);A[N+r][N+q]=G0[s0]+sum(mul(g[c],TW[q,r,c]) for c in cc if (q,r,c) in TW)
    return A
def odd(B,P,A,border=False):
    """signs of Q; with border=True also W_i = max D_i(v)^2/Q(v) for i=0..80 (or None)"""
    ka,d=P[0],P[6];n=N+HF;D=list(d)+[(((ka[i] if i in (0,M//2) else ka[i]+ka[M-i])<<S)//fr(B[i])) for i in range(HF)];D=[v if abs(v)>=ONE//10**12 else -ONE//10**12 for v in D]
    R=[[A[N+i][k] if k<=N+i else A[k][N+i] for k in range(n)] for i in range(HF)] if border else [];W=[A[N+i][N+i] for i in range(HF)]
    A=[list(q) for q in A]
    for i in range(n): A[i][i]+=(ONE<<S)//D[i]
    neg=0
    for k in range(n):
        d=A[k][k]
        if abs(d)<ONE>>60: return None
        neg+=d<0;col=[A[i][k] for i in range(k+1,n)]
        for i in range(k+1,n):
            f=(col[i-k-1]<<S)//d;a=A[i];a[k+1:i+1]=[x-((f*c)>>S) for x,c in zip(a[k+1:i+1],col)]
        for i,a in enumerate(R):
            f=(a[k]<<S)//d;W[i]-=(f*a[k])>>S;a[k+1:]=[x-((f*c)>>S) for x,c in zip(a[k+1:],col)]
    if neg!=sum(v<0 for v in D): return None
    return W if border else True
def improve(lo,up,B,ct,y,B1,T):
    """own replay of D_i^2 <= (T sum kappa - V) W_i and |D_i-D_j| <= |i-j|/160 until B <= B1"""
    assert all(Fr(fr(Fr(v)),ONE)==Fr(v) for v in B)      # doubles of this size are exact in 240 bits
    b=[fr(Fr(v)) for v in B];b1=[fr(Fr(v)) for v in B1];tiny=ONE>>200
    if all(x<=z for x,z in zip(b,b1)): return True
    for turn,dl in [(t,q) for t in (0,1,2) for q in ('1/10000','1/20000','1/50000','1/100000','3/10000','1/1000','3/1000','1/100')[:4 if t==0 else 8]]:
        P=prep(y,dl);v=even(lo,up,ct,P,T)
        if v is None: continue
        gp=max(0,-v)+tiny;G=gram(P)
        for _ in range(80):
            W=odd([Fr(x,ONE) for x in b],P,G,True)
            if W is None: break
            q=[min(x,isqrt(gp*(max(w,0)+tiny))+1) for x,w in zip(b,W)];q=[min(z+fr(Fr(abs(i-j),M))+1 for j,z in enumerate(q)) for i in range(HF)];q=[min(x,z) for x,z in zip(b,q)];ch=max(x-z for x,z in zip(b,q));b=q
            if all(x<=z for x,z in zip(b,b1)): return True
            if ch*(10**3,10**5,10**7)[turn]<=max(b): break
    return False
def leaf(a):
    i,r,T=a;b=None
    for dl in ('0','1/2000000','1/500000','1/150000','1/60000','1/25000'):
        P=prep(r[4],dl);v=even(r[0],r[1],r[3],P,T)
        if v is not None and v>0 and odd([Fr(z) for z in r[2]],P,gram(P)): return i,True,float(Fr(v,ONE)/Fr(sum(P[0]),ONE))
    return i,False,0.
def walk(d):
    """own tree walk: boxes are computed from the splits; a leaf may carry a larger box, which is then checked instead. returns jobs, open nodes, problems"""
    import numpy as np,glob
    E={}
    for f in sorted(glob.glob(d+'/*.npz')):
        z=np.load(f)
        for k in ('imp','leaf','spl','big'):
            if k+'_id' in z.files:
                c={q:z[k+'_'+q] for q in {'imp':('id','ct','y','B1'),'leaf':('id','ct','y','val'),'spl':('id','j','cut','a','b'),'big':('id','l','u','B')}[k]}
                for i,n in enumerate(c['id'].tolist()): E.setdefault(n,{'imp':[],'leaf':[],'spl':[],'big':[]})[k].append((c,i))
    h=nextafter(float(2/mp.pi),inf);h=nextafter(h,inf);l=[-h]*K;l[0]=0.;B=[nextafter(max(i/160,1/480),inf) for i in range(HF)];st=[(0,tuple(l),(h,)*K,tuple(B))];J=[];op=bad=used=0;tot=len(E)
    while st:
        n,l,u,B=st.pop();e=E.get(n)
        if e is None: op+=1;continue
        used+=1
        for c,i in e['imp']:
            b1=c['B1'][i].tolist()
            if any(x<z for x,z in zip(b1,B)): J.append(('imp',n,l,u,B,c,i,0.));B=tuple(min(x,z) for x,z in zip(b1,B))
        if len(e['leaf'])+len(e['spl'])!=1: op+=1;bad+=len(e['leaf'])+len(e['spl'])>1;continue
        if e['leaf']:
            if e['big']:
                c,i=e['big'][0];a,b,q=[tuple(c[x][i].tolist()) for x in ('l','u','B')]
                if all(x<=z for x,z in zip(a,l)) and all(x>=z for x,z in zip(b,u)) and all(x>=z for x,z in zip(q,B)): l,u,B=a,b,q
                else: bad+=1
            c,i=e['leaf'][0];J.append(('leaf',n,l,u,B,c,i,float(c['val'][i])))
        else:
            c,i=e['spl'][0];j,x=int(c['j'][i]),float(c['cut'][i]);bad+=not l[j]<=x<=u[j];st.append((int(c['a'][i]),l,u[:j]+(x,)+u[j+1:],B));st.append((int(c['b'][i]),l[:j]+(x,)+l[j+1:],u,B))
    return J,op,bad+(used!=tot)
def key(a): return hashlib.sha256(repr((a[0],a[2:])).encode()).hexdigest()
def job(a):
    k,n,l,u,B,ct,y,b1,T=a
    if k=='leaf': r=leaf((n,(l,u,B,ct,y),T));return k,n,r[1],r[2],key(a)
    return k,n,improve(l,u,B,ct,y,b1,T),inf,key(a)
if __name__=='__main__':
    """usage: ver3.py dir T processes [n_tight n_leaves n_improvements]   (without the numbers: everything)
    CACHE=file: checks that passed are appended to the file (hash of ALL inputs of the check, and the margin) and not repeated in a later run"""
    import random
    from multiprocessing import Pool
    d,T,p=sys.argv[1],sys.argv[2],int(sys.argv[3]);t=time.time();J,op,bad=walk(d);L=sorted([j for j in J if j[0]=='leaf'],key=lambda j:j[7]);I=[j for j in J if j[0]=='imp'];print('leaves',len(L),'improvements',len(I),'open',op,'problems',bad,flush=True);full=len(sys.argv)<5
    if not full: a,b,c=map(int,sys.argv[4:7]);random.seed(5);L=L[:a]+random.sample(L[a:],b);I=random.sample(I,c)
    Q=((k,n,l,u,B,c['ct'][i].tolist(),c['y'][i].tolist(),c['B1'][i].tolist() if k=='imp' else None,T) for k,n,l,u,B,c,i,_ in L+I);N_=len(L)+len(I);z=[];fail=[]
    cf=os.environ.get('CACHE');old={}
    if cf and os.path.exists(cf): old={q.split()[0]:float(q.split()[1]) for q in open(cf) if q.endswith('\n')}
    def todo():
        for a in Q:
            h=key(a) if old else ''
            if h in old: z.append((a[0],a[1],True,old[h],h))
            else: yield a
    with Pool(p) as pool:
        for r in pool.imap_unordered(job,todo(),4 if full else 1):
            z.append(r)
            if not r[2]: fail.append(r[:2])
            elif cf: open(cf,'a').write('%s %r\n'%(r[4],r[3]))
            if len(z)%500==0: print(len(z),'of',N_,'failed',fail[:9],'%.0fs'%(time.time()-t),flush=True)
    print('checked',len(z),'failed',len(fail),fail[:20],'smallest V-T %.4e'%min(r[3] for r in z),'%.0fs'%(time.time()-t));print('ALL PROVEN' if full and not op and not bad and not fail else 'not complete')
