import subprocess,math
from concurrent.futures import ThreadPoolExecutor as P
def right(v,H):
    o=subprocess.run(['./b',str(v),str(H),'0',str(42/v),'-18','.9'],capture_output=True,text=True).stdout.split('\n')[-2]
    x=o.split();return float(x[x.index('right')+1]),float(x[x.index('left')+1])
def thr(v):
    lo,hi=.002,2
    for _ in range(9):
        m=math.sqrt(lo*hi);R,L=right(v,m)
        if R>L:lo=m
        else:hi=m
    return v,math.sqrt(lo*hi)
with P(2) as ex:
    for v,h in ex.map(thr,(.1,.15,.2,.3,.4)):
        g=1/math.sqrt(1-v*v)-1;print(v,'Hc %.4f'%h,'gamma-1 %.5f'%g,'ratio Hc/(g-1) %.2f'%(h/g))
