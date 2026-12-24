import numpy as np
from scipy.integrate import quad
from scipy.special import kn
from scipy.optimize import brentq
# isotropic bond network, stiffness of bond along n: k(n)=1+g n.M.n ; f=(kap/2)<k (n.e.n)^2>, mu0=kap/15=1
N=400;c,wc=np.polynomial.legendre.leggauss(40);ph=2*np.pi*np.arange(80)/80
nv=np.array([[np.sqrt(1-a*a)*np.cos(p),np.sqrt(1-a*a)*np.sin(p),a] for a in c for p in ph]);w=np.repeat(wc/2/80,80)
B=[]
for i in range(3): b=np.zeros((3,3));b[i,i]=1;B.append(b)
for i,j in((1,2),(0,2),(0,1)): b=np.zeros((3,3));b[i,j]=b[j,i]=2**-.5;B.append(b)
G=np.array([np.einsum('ni,ij,nj->n',nv,b,nv) for b in B])
def C(gM):
    k=1+np.einsum('ni,ij,nj->n',nv,gM,nv);return 15*(G*(w*k))@G.T
def Y(C_,n): v=np.array([n@b@n for b in B]);return 1/(v@np.linalg.solve(C_,v))
rng=np.random.default_rng(0);M=rng.normal(size=(3,3));M+=M.T;e=rng.normal(size=(3,3));e+=e.T
t=np.trace;num=(w*np.einsum('ni,ij,nj->n',nv,e,nv)**2*np.einsum('ni,ij,nj->n',nv,M,nv)).sum()
print('avg check',num,(t(M)*t(e)**2+2*t(M)*t(e@e)+4*t(e)*t(M@e)+8*t(M@e@e))/105)
E0=Y(C(np.zeros((3,3))),np.eye(3)[2]);print('E0/mu',E0)
z=np.eye(3)[2];x=np.eye(3)[0]
S={'one':np.diag([-.5,-.5,1]),'iso':np.eye(3)/3,'mix':np.diag([0,0,1.])}
gam=lambda M,n:1+(t(M)+n@M@n)/4
q=np.array([abs(nv@z)@(w*(1+np.einsum('ni,ij,nj->n',nv,S['one'],nv)))/(abs(nv@z)@w)]);print('gamma chk',q,gam(S['one'],z))
for tgt in(1.5,2.0):
  for k,s in S.items():
    hi=2 if k=='one' else 60
    f=lambda a:Y(C(a*s),z)/E0-tgt
    if f(hi*.99999)<0: print(tgt,k,'unreachable max',f(hi*.99999)+tgt);continue
    a=brentq(f,0,hi*.99999);Cm=C(a*s)
    gz,gx=gam(a*s,z),gam(a*s,x)
    print(tgt,k,'a',round(a,3),'Ex',round(Y(Cm,x)/E0,3),'gamma z,x',round(gz,3),round(gx,3),'Kc z,x',round((tgt*gz)**.5,3),round((Y(Cm,x)/E0*gx)**.5,3),'M2',round(a*a*np.sum(s*s),3),'eig',np.linalg.eigvalsh(Cm)[0].round(3))
Cm=C(2*S['one']);print('one-way at bond-zero limit',Y(Cm,z)/E0,Y(Cm,x)/E0,np.linalg.eigvalsh(Cm)[0])
# Debye free energy steel, stiffness x k
n=8.49e28;kB=1.380649e-23
def F(T,th): 
    D=3*(T/th)**3*quad(lambda y:y**3/np.expm1(y),0,th/T)[0]
    return n*kB*T*(9/8*th/T+3*np.log(-np.expm1(-th/T))-D)
T=300;th=470;V=1/7870
for k in(1.5,2):
    d=F(T,th*k**.5)-F(T,th);print('k',k,'dF J/m3',d,'classical',1.5*n*kB*T*np.log(k),'per 1kg kJ',d*V/1e3,'adiabatic T',T*k**.5)
print('3nkT',3*n*kB*T,'T/k',300/1.5,'melt k Fe',300/1811)
# rod sword 1 kg, 1 m
A=V/1.0;a=(A/np.pi)**.5;u0=3*n*kB*T;X=.5
for lam in(.01,.03,.1,1):
    s=a/lam;El=u0*X*X*(np.pi*a*a+2*np.pi*a*lam*kn(1,s)/kn(0,s))
    print('lam',lam,'field energy kJ',El/1e3,'Lambda GeV',lam*np.sqrt(2*3.1615e-26*u0)/1.602e-10,'fc GHz',2.998e8/(2*np.pi*lam)/1e9)
