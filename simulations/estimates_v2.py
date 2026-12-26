"""第2版の本文で使う概算値"""
import math
from scipy.special import kn
kB=1.380649e-23;e=1.602177e-19;mu0=1.25664e-6;muB=5.788e-5;c=299792458.;Fe,W,N2=4.28,.53,.072
q=1.5*kB*1811/Fe/e;nFe=7000/55.85/1.66054e-27;nc=12800/55.85/1.66054e-27
rmin=nc*q;rA=1.2*rmin;rS=6.25*rA
print(f'looseness at melting {q:.3f}; rho_A min: molten iron {nFe*q:.2e}, core {rmin:.2e}; used rho_A {rA:.2e} rho_S {rS:.2e}')
l=.09/.223*.01;lA=2.5*l;print(f'range {l*1e3:.1f} mm, 1/mA {lA*1e3:.1f} mm, {c/2/math.pi/lA/1e9:.1f} GHz')
def vol(L=1.,a=math.sqrt(1/7870/math.pi)):
    z=a/l;return L*(math.pi*a*a+2*math.pi*a*l*kn(1,z)/kn(0,z))
u=rS*Fe*e
print(f'sword x1.2 {u*.2*vol()/1e6:.1f}, x1.5 {u*.5*vol()/1e6:.1f}, edge x1.2 {u*.2*vol(.1,1e-3)/1e6:.3f}, x1.5 {u*.5*vol(.1,1e-3)/1e6:.3f} MJ')
w=rS*N2*e*3.75*(2*l+.001);print(f'air blade {w*.002/1e3:.0f} kJ, wall {w/1e6:.0f} MJ/m2, 20 cm shield {w*math.pi*.01/1e6:.2f} MJ')
for n,Tc in ((1e28,600),(3e28,900)):
    s=.5*n*kB*Tc/e;k=1-s/rA/W;k2=1+s/rS/W;print(f'stone {Tc} K: water k={k:.3f} (20 C like {293.15/k-273.15:.0f} C, boils {373.15*k-273.15:.0f} C, lift {300*(k**-.5-1):.0f} K), strengthening k={k2:.3f} (like {293.15/k2-273.15:.0f} C), iron -{s/rA/Fe:.2%} +{s/rS/Fe:.2%}')
for T in (300,373):print(f'runaway of water at {T} K beyond {1-1.5*3.34e28*kB*T/(rA*W*e):.0%}')
Lam=2*mu0*rA*e*muB**2/(.0066/4.343/1e3*c)*.75;print(f'ws^2/g < {Lam:.1e} eV; saturated iron {(2.2*8.5e28)**2*Lam/4/rA**2:.1e} eV')
chi,n,V=.03,3.34e28,.07;tw=2/math.log(5)*8766;t0=7/math.log(5);ep=.02*W;ka=n*chi*ep*e*3/tw
print(f'tau_0 {t0:.1f} d, tau_w {tw/8766:.2f} y, chi max {(rA-7.6e28*q)/7.6e28:.3f}, kappa {ka:.0f}, cell {1e9*(100*kB*310/ka)**(1/3):.0f} nm, water shift {.5*ka/(2.257e6*958)*373:.0e} K')
b=(1+rS/n/chi)/(1+rA/n/chi);print(f"blessing costs {b:.1f} times a curse")
for t in (1,3,10):print(f'  curse {t} h: {(ka*tw/t*V+rA*ep*3/t*e*V)/1e6:.2f} MJ')
g=ka*tw/288;eh=g/(n*chi*e);print(f'healing field {eh:.1e} eV, amplitude 1/{math.sqrt(.3/eh):.0f}, 3kT structure {1e9*(3*kB*310/g)**(1/3):.0f} nm')
