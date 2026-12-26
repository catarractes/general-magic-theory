"""第1版の比例結合で、水の球が自分の沸点をどれだけ下げるか。長さは射程(1 cm)を単位とする"""
import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq
def centre(R,a):
    f=lambda s,y:np.vstack([y[1],R*R*(y[0]+a/(1+np.clip(y[0],-.95,None)))])
    s=np.linspace(0,1,200);o=solve_bvp(f,lambda p,q:np.array([p[1],q[1]+(1+R)*q[0]]),s,np.zeros((2,200)),S=np.array([[0,0],[0,-2.]]),tol=1e-6,max_nodes=20000)
    return o.sol(0)[0] if o.success else np.nan
def boil(R,ratio):
    """小さな水滴が 100 度で沸くときの、半径 R の水の沸点 [C]。ratio は u0 が第1版の値の何倍か"""
    g=lambda T:T-373.15*(1+centre(R,T/300/(4*ratio)))
    Ts=np.linspace(150,373.1,40);v=[g(T) for T in Ts]
    for i in range(39):
        if v[i]<0<=v[i+1]:return brentq(g,Ts[i],Ts[i+1],xtol=.05)-273.15
    return np.nan
if __name__=='__main__':
    for r in (1.2,3,10,25):print(r,[round(boil(R,r),1) for R in (.1,1,10)])
