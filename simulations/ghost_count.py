"""第2版の自由度の数を、一様な物質中の線形の揺らぎで数える（3.5節）"""
import numpy as np, itertools
from scipy.linalg import eig
eta=np.diag([-1.,1,1,1]);idx=[(a,b) for a in range(4) for b in range(a,4)]
B=[]
for a,b in idx:
    m=np.zeros((4,4));m[a,b]=m[b,a]=1;B.append(m)          # S_{mu nu} lower indices
def tr(X):return np.trace(eta@X)
def bil(f):                                                # symmetric matrix of a quadratic form
    n=len(B);M=np.zeros((n,n))
    for i in range(n):
        for j in range(n):M[i,j]=(f(B[i]+B[j])-f(B[i]-B[j]))/4
    return M
dot=lambda X,Y:np.trace(eta@X@eta@Y)
# quadratic action  S = 1/2 h^dag K(p) h ; p=(w,k)  p_mu lower = (-w,k)
def FPkin(p):
    P=eta@p                                                # upper index
    p2=p@P
    def f(X):
        v=X@P                                              # X_{mu nu}p^nu
        return -.5*p2*dot(X,X)+(v@eta@v)-(P@X@P)*tr(X)+.5*p2*tr(X)**2
    return bil(f)
FPm=bil(lambda X:-.5*(dot(X,X)-tr(X)**2))
def matter(vs,ver):
    T=np.zeros((4,4))
    for v in vs:
        g=1/np.sqrt(1-v@v);u=g*np.r_[1,v];T+=(eta+np.outer(u,u))/3/len(vs)   # upper indices, projector on space of the stream
    Y=(lambda X:X@eta@X) if ver=='S^2' else (lambda X:X@eta@X-tr(X)*X)
    return bil(lambda X:-.5*np.sum(T*Y(X)))
def modes(k,q,vs,ver,m2=1.):
    kv=np.array(k,float);K=lambda w:FPkin(np.r_[-w,kv])
    K0,Kp,Km=K(0.),K(1.),K(-1.);A2=(Kp+Km)/2-K0;A1=(Kp-Km)/2;A0=K0+m2*FPm+q*matter(vs,ver)
    n=10;I=np.eye(n);Z=np.zeros((n,n))
    w,V=eig(np.block([[Z,I],[-A0,-A1]]),np.block([[I,Z],[Z,A2]]))
    out=[]
    for i in range(2*n):
        if not np.isfinite(w[i]) or abs(w[i])>1e5 :continue
        x=V[:n,i];x=x/np.linalg.norm(x)
        if np.linalg.norm((A2*w[i]**2+A1*w[i]+A0)@x)>1e-6*(1+abs(w[i])**2):continue
        s=(x.conj()@(2*A2*w[i]+A1)@x).real*w[i].real
        out.append((w[i],s))
    return out
def show(t,k,q,vs,ver):
    o=[a for a in modes(k,q,vs,ver) if a[0].real>1e-6 or abs(a[0].imag)>1e-6]
    o=sorted(o,key=lambda a:a[0].real);re=[a for a in o if abs(a[0].imag)<1e-4]
    print('%-34s %-8s modes %d  negative-energy %d  complex %d  w:'%(t,ver,len(re),sum(a[1]<0 for a in re),len(o)-len(re)),' '.join('%.3g%s'%(a[0].real,'(-)' if a[1]<0 else '') for a in re))
k=[.3,.5,.7];r=np.zeros(3);v=np.array([.05,0,0])
show('vacuum',k,0,[r],'S^2')
for q in(.04,.5,1.5):
    show('matter at rest q=%.2f'%q,k,q,[r],'S^2');show('matter at rest q=%.2f'%q,k,q,[r],'S^2-SS')
for q in(.04,.5):
    show('two streams +-0.05c q=%.2f'%q,k,q,[v,-v],'S^2');show('two streams +-0.05c q=%.2f'%q,k,q,[v,-v],'S^2-SS')
# how the bad mode scales with speed
for s in(.2,.1,.05,.02):
    o=[a[0].real for a in modes(k,.04,[np.array([s,0,0]),-np.array([s,0,0])],'S^2') if a[0].real>1e-6];print('speed',s,'heaviest w %.3g'%max(o),' product w*v %.2f'%(max(o)*s))
# second derivative in S_00 for random directions and random fields
rng=np.random.default_rng(0);mx={'S^2':0,'S^2-SS':0}
for _ in range(2000):
    X=rng.normal(size=(4,4));X=X+X.T;n=rng.normal(size=4);E=np.zeros((4,4));E[0,0]=1
    for ver in mx:
        Y=(lambda X:X@eta@X) if ver=='S^2' else (lambda X:X@eta@X-tr(X)*X)
        f=lambda t:n@Y(X+t*E)@n;mx[ver]=max(mx[ver],abs(f(1)-2*f(0)+f(-1)))
print('largest second derivative in S00:',mx)
rnd=np.random.default_rng(2);bad=0;N=0;cmin=9
for _ in range(400):
    k_=rnd.normal(size=3)*10**rnd.uniform(-1,1);q=rnd.uniform(0,1.5);vs=[rnd.normal(size=3)*.02 for _ in range(3)]
    o=[a for a in modes(k_,q,vs,'S^2-SS') if a[0].real>1e-6 or abs(a[0].imag)>1e-6];N+=1
    bad+=(len(o)!=5 or any(abs(a[0].imag)>1e-4 or a[1]<0 for a in o))
print('random tests of S^2-SS: bad',bad,'of',N)
