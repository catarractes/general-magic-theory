import numpy as np
# transverse mode of massive antisymmetric field with m^2(x)=1-D*prof(x):  Pi_tt = m2 d/dx( (1/m2) dPi/dx ) - m2 Pi ; compare scalar: a_tt=a_xx-m2 a
def growth(D,L,N,Lx=20.,vec=True):
    h=Lx/N;x=(np.arange(N)+.5)*h-Lx/2;xh=(np.arange(N+1))*h-Lx/2
    m2=lambda x:1-D*np.exp(-(x/L)**2)
    c=m2(x);ih=1/m2(xh+1e-9*0+h*.137*0)
    A=np.zeros((N,N))
    for i in range(N):
        if vec:
            l,r=ih[i],ih[i+1];p=c[i]
        else:l=r=p=1
        A[i,i]+=-(p*(l+r))/h/h-c[i]
        if i>0:A[i,i-1]+=p*l/h/h
        if i<N-1:A[i,i+1]+=p*r/h/h
    w=np.linalg.eigvals(A) # = -omega^2 = growth^2
    return np.max(np.real(np.sqrt(w.astype(complex))))
for D,L in((.5,1),(.9,1),(1.2,.4),(1.2,4),(2,.4),(5,.4)):
    print('D=%.1f L=%.1f'%(D,L),'scalar %.3f'%growth(D,L,400,vec=False),'vector',[round(growth(D,L,N),2) for N in(200,401,800,1200)])
