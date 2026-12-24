"""磁石型魔石の平均場自由エネルギー（本文 6.4 節）"""
import numpy as np
kB=1.380649e-23;U=2.71e10;Eb=5.0;na=8e28
P=np.linspace(-.9999,.9999,8001)
S=-(1+P)/2*np.log((1+P)/2)-(1-P)/2*np.log((1-P)/2)
def f(T,phs,ym=0.,Tc=600.,n=1e28):
    us=U*(phs/4.28)**2;Tsr=Tc-2*us/(n*kB);y=P.copy()
    for _ in range(80): y=P-.75*na*kB*T*(phs/Eb)/(1+phs*(y+ym)/Eb)/us
    return -.5*n*kB*Tsr*P*P-n*kB*T*S+us*(y*y-2*y*P)-2*us*ym*P+1.5*na*kB*T*np.log(1+phs*(y+ym)/Eb)
def cool(phs,ym,Tc=600.):
    i=None
    for T in np.arange(1.3*Tc,299,-2.):
        g=f(T,phs,ym,Tc)
        if i is None: i=int(np.argmin(g))
        while True:
            if i>0 and g[i-1]<g[i]: i-=1
            elif i<len(P)-1 and g[i+1]<g[i]: i+=1
            else: break
    return P[i]
def threshold(phs,Tc=600.):
    lo,hi=0.,8.
    if cool(phs,hi,Tc)<0: return np.nan
    for _ in range(9):
        m=(lo+hi)/2
        if cool(phs,m,Tc)>0: hi=m
        else: lo=m
    return (lo+hi)/2
