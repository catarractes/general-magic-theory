"""論文中の概算値をまとめて再計算する。単位は特記なき限り SI、エネルギーは eV。"""
import math
from scipy.special import kn
kB=1.380649e-23;e=1.602177e-19;hb=1.054572e-34;c=2.997925e8;muB=5.788382e-5;mu0=4e-7*math.pi
R={}
def out(k,v,u=''): R[k]=v;print(f'{k:44s} {v:.4g} {u}')
T=300.;EFe=4.28;EH2O=.53;EN2=.072
# --- 質量・カットオフ
lS,lA=.01,.025
out('m_S [eV]',hb*c/lS/e);out('m_A [eV]',hb*c/lA/e)
out('f_S [GHz]',c/2/math.pi/lS/1e9);out('f_A [GHz]',c/2/math.pi/lA/1e9)
out('1/m_A [ps]',lA/c*1e12);out('1 s in 1/m_A',c/lA)
# --- 安定条件
uw=3*3.34e28*kB*T;U=uw*(EFe/EH2O)**2
out('3nkT water [J/m3]',uw);out('u0(Fe) lower bound',U)
s=1.2;x=(-1+math.sqrt(1-1/s))/2;bg=-x*EH2O;out('background in water at 1.2 bound [eV]',bg)
out('c/w upper bound [1/eV]',(lS/lA)**2/2/bg);cw=.5;out('direct weakening limit [eV]',(lS/lA)**2/2/cw)
out('Lambda [GeV]',lS*math.sqrt(2*hb*c*U)/e/1e9)
def rod(x,L=1.,a=math.sqrt(1/7870/math.pi)):
    q=a/lS;return U*x*x*L*(math.pi*a*a+2*math.pi*a*lS*kn(1,q)/kn(0,q))
out('sword 1.2x [MJ]',rod(.2)/1e6);out('sword 1.5x [MJ]',rod(.5)/1e6);out('edge 10cm 1.5x [MJ]',rod(.5,.1,1e-3)/1e6)
out('edge silver 1.5x [MJ]',rod(.5,.1,1e-3)*(2.95/EFe)**2/1e6)
# --- 断熱・熱
out('T adiabatic 1.5x [K]',T*math.sqrt(1.5));out('k melt Fe',T/1811);out('k freeze water 20C',293.15/273.15);out('k ignite 570K',300/570)
out('COP pulsed steel k=1.5',1/(math.sqrt(1.5)-1))
# --- 風
out('k solid N2',T/63.15);out('p N2 needed [kPa]',T/63.15*12.5)
uN=U*(EN2/EFe)**2*16;out('blade 10cm [kJ]',uN*math.pi*1e-4*.1/1e3);out('foothold [kJ]',uN*.09*.02/1e3);out('wall 1m2 [MJ]',uN*.02/1e6)
out('blade max thickness [mm]',1e3*lS*math.sqrt(U*(EN2/EFe)**2/(3*2.15e28*kB*T)));out('k flesh in blade field',1+(T/63.15-1)*EN2/EH2O+0)
out('v for 1MPa solid [m/s]',math.sqrt(2e6/1000));out('v for 1MPa air [m/s]',math.sqrt(2e6/1.2))
for n,E,nd,Tb in(('LN2',.072,1.74e28,77),('LOX',.09,2.15e28,90),('LH2',.0104,2.1e28,20)): out(f'max stable {n} [mm]',1e3*lS*math.sqrt(U*(E/EFe)**2/(3*nd*kB*Tb)))
# --- スピン結合
UA=U*(lS/lA)**2
sself=8.49e28*e*EFe**2/(2*UA);out('spin self field, w_s=w [T]',sself/muB);out('w_s/w bound',math.sqrt(kB*T/e/sself))
f=1.91;th=300/288;d=5.6e-4*1013*th**.8;att=.182*f*f*1013*th**2*6.14e-5/(d*(1+(f/d)**2));out('O2 attenuation 1.91GHz [dB/km]',att)
w=2*math.pi*f*1e9;chi=att/1e3/4.342945*c/w
def tau(r): return 2*UA/EFe**2/(w*chi*(r/muB)**2/mu0)
out('tau_air at 1e-2 [us]',tau(1e-2)*1e6);out('w_s/w for 1 s',1e-2*math.sqrt(tau(1e-2)));r=7e-5;out('tau_air at 7e-5 [s]',tau(r))
wa=sself*r;out('iron w|a| [eV]',wa);out('iron S [eV]',cw*wa**2);out('boil shift [mK]',cw*wa**2/EH2O*373*1e3)
# --- 魔力弾
Rl=lA*math.sqrt(2/.07);V=(math.pi/2)**1.5*Rl**3;out('lump radius [cm]',Rl*100);out('FWHM diameter [cm]',Rl*2*math.sqrt(math.log(2))*100)
A=EFe*math.sqrt(1e5/V/2/UA);out('amplitude 100 kJ [eV]',A);out('S carried [eV]',cw*A*A);out('F for A=8F [eV]',A/8)
out('air mass inside [g]',V*1200)
g=lambda v:1/math.sqrt(1-v*v)-1
for v,n in((1e-7,'30 m/s'),(.1,'0.1c')): out(f'reflect w phi {n} [eV]',.47/cw*(.5*v*v if v<1e-4 else g(v)))
out('1 meV wall [J/m2]',U*(1e-3/EFe)**2*.02);out('v stopped by 1meV [c]',math.sqrt(2*1e-3*cw/.47))
# --- 着弾
chik=310*40/1.8e-5;ts=5e-12;om=2*2*math.pi*c/2/math.pi/lA*.9;S=cw*A*A/EH2O
out('water absorption time [ns]',1e5/V/(.5*om**2*ts*S*S*chik)*1e9)
Vb=4/3*math.pi*.15**3;out('dT in 15cm ball [K]',4e4/(4186*1000*Vb));out('pressure [MPa]',.2*4e4/Vb/1e6)
# --- 魔石
for n,Tc in((1e28,600),(3e28,900)): out(f'stone max w phi n={n:.0e} Tc={Tc}',EFe*math.sqrt(.5*n*kB*Tc/U))
k1=1-.08/EH2O;q=1/math.sqrt(k1);out('k at 0.08 eV',k1);out('heat pump COP',1/(q-1));out('heat per cycle [kJ/L]',4.186*(278-298/q));out('stone field [kJ/L]',2*U*(.08/EFe)**2*1e-3/1e3)
out('defect energy for .042 eV [MJ/kg]',2*U*(5/EFe)**2*.042/5/3000/1e6)
# --- 回復
sph=lambda ph,R_=.01:U*(ph/EFe)**2*4*math.pi*(R_**3/3+R_*lS**2*(1+R_/lS))
for n,Te in(('coagulate',338),('nerve block',281),('metabolism',287)):
    kk=310/Te;out(f'k {n}',kk);out(f'field {n} [J]',sph((kk-1)*EH2O))
out('body field [MJ]',U*((310/287-1)*EH2O/EFe)**2*.07/1e6);out('rate gain +5K',2.5**.5);out('metabolism ratio',2.5**-2.3)
out('1e6 casters [MW]',1e6*4e6/86400/1e6)
