import numpy as np
from scipy.integrate import solve_ivp
M2=6.25
def Uf(X,ph,p,c): return (1+X)**(p-1)+2*c*M2*(ph+c*X), (p-1)*(1+X)**(p-2)+2*c*c*M2
def run(p,c,A,pol,khat,k,Tm=60.):
    ks=k*np.array(khat)/np.linalg.norm(khat)
    PP=np.eye(3)*(k*k)-np.outer(ks,ks)
    # background: b0,P0,phi,phid ; perturbation matrix 8x8 (db3,dP3,dphi,dphid)
    U0=(1+A*A)**(p-1)
    if pol: b=np.array([A,0,0]);P=np.array([0,np.sqrt(U0)*A,0]);ph=-c*A*A
    else: b=np.array([0,0,A]);P=np.zeros(3);ph=-c*A*A/2
    y0=np.concatenate([b,P,[ph,0]])
    def f(t,y):
        b,P,ph,pd=y[:3],y[3:6],y[6],y[7];Z=y[8:].reshape(8,-1);X=b@b;U,dU=Uf(X,ph,p,c)
        d=np.concatenate([P,-U*b,[pd,-M2*(ph+c*X)]])
        J=np.zeros((8,8));J[:3,3:6]=np.eye(3)+PP/U
        J[3:6,:3]=-np.outer(ks,ks)-U*np.eye(3)-2*dU*np.outer(b,b);J[3:6,6]=-2*c*M2*b
        J[6,7]=1;J[7,6]=-(k*k+M2);J[7,:3]=-2*c*M2*b
        return np.concatenate([d,(J@Z).ravel()])
    Z=np.eye(8);y=np.concatenate([y0,Z.ravel()]);lg=0;gs=[];n=10
    for i in range(n):
        s=solve_ivp(f,(0,Tm/n),y,rtol=1e-7,atol=1e-9,method='DOP853').y[:,-1]
        Z=s[8:].reshape(8,8);q,r=np.linalg.qr(Z);gs.append(np.log(np.abs(np.diag(r))));y=np.concatenate([s[:8],q.ravel()])
    return np.max(np.mean(gs[2:],axis=0))/(Tm/n)
print('growth rate (1/time in 1/mA); columns k=',[.2,.4,.8,1.5,3,6,12])
for p,c,A in((.93,.05,2.4),(.7,0,2.4),(.55,0,2.4),(.4,0,2.4)):
    for pol,n in((0,'linear'),(1,'rotating')):
        r=[]
        for k in(.2,.4,.8,1.5,3,6,12):
            r.append(max(run(p,c,A,pol,kh,k,30. if k>5 else 60.) for kh in((1,0,0),(0,0,1),(1,0,1))))
        print(p,c,n,['%.2f'%x for x in r],flush=True)
