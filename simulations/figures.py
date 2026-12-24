import re,sys,os,numpy as np,matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import magic_stone as ms
plt.rcParams.update({'font.family':'Noto Sans CJK JP','font.size':8.5,'axes.edgecolor':'#9c9c9c','axes.linewidth':.7,'axes.labelcolor':'#191919','xtick.color':'#666666','ytick.color':'#666666','axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.color':'#e7e7e7','grid.linewidth':.6,'lines.linewidth':1.7,'legend.frameon':False,'mathtext.fontset':'cm','axes.unicode_minus':False,'pdf.fonttype':3})
B,O,A,Y='#257de0','#f47230','#00b894','#6a4ce2';ink='#191919'
EN=len(sys.argv)>1 and sys.argv[1]=='en'   # python3 figures.py en で英語版
F='../figures/en/' if EN else '../figures/ja/'
os.makedirs(F,exist_ok=True)
if EN: plt.rcParams['font.family']='DejaVu Sans'
if EN: plt.rcParams['font.size']=8
L=lambda ja,en: en if EN else ja
def tag(a,s): a.set_title(s,loc='left',fontsize=9,color=ink)
# --- 1 steel
K0=lambda T:30+70*np.exp(.019*((T-273.15)+50));s0=lambda T:400+1e5/(491+1.8*(T-273.15))-189
k=np.linspace(1,3,100);fig,ax=plt.subplots(1,2,figsize=(6.3,2.6))
for Tf,co,lb in ((lambda k:300+0*k,B,L('300 K のまま','held at 300 K')),(lambda k:300*k**.5,O,L('断熱的に強化（$T=300\\sqrt{k}$ K）','adiabatic ($T=300\\sqrt{k}$ K)')),(lambda k:300*k,A,L('加熱して補償（$T=300k$ K）','heated to compensate ($T=300k$ K)'))):
    Te=Tf(k)/k;K=k*K0(Te);s=k*s0(Te);ax[0].plot(k,K,color=co,label=lb);ax[1].semilogy(k,(K/s)**2/np.pi*1e3,color=co)
ax[0].set(xlabel=L('強化の倍率 $k$','Strengthening factor $k$'),ylabel=L('破壊靱性 $K_c$ [MPa$\\sqrt{\\rm m}$]','Fracture toughness $K_c$ [MPa$\\sqrt{\\rm m}$]'),ylim=(0,1050));ax[1].set(xlabel=L('強化の倍率 $k$','Strengthening factor $k$'),ylabel=L('臨界亀裂長 $a_c$ [mm]','Critical crack length $a_c$ [mm]'),ylim=(.4,500));tag(ax[0],'(a)');tag(ax[1],'(b)')
fig.legend(*ax[0].get_legend_handles_labels(),loc='upper center',ncol=3,bbox_to_anchor=(.5,1.06),fontsize=8);fig.tight_layout();fig.savefig(F+'steel.pdf',bbox_inches='tight');plt.close()
# --- 2 lumps
def rd(n,key='E/E0'):
    t=[];v=[]
    for l in open(f'../data/{n}.txt'):
        m=re.match(r't(\d+) ',l);q=re.search(key+r' (-?[\d.]+|-?nan)',l)
        if m and q and 'nan' not in q.group(1): t.append(int(m.group(1)));v.append(float(q.group(1)))
    return np.array(t),np.array(v)
fig,ax=plt.subplots(figsize=(5.2,3.0))
for n,co,lb,mk in (('rot_p0.93_A12_deformed',B,L('回転, $p=0.93$, $A=12F$（変形あり）','rotating, $p=0.93$, $A=12F$ (deformed)'),'o'),('rot_p0.70_A2.4_deformed',O,L('回転, $p=0.70$, $A=2.4F$（変形あり）','rotating, $p=0.70$, $A=2.4F$ (deformed)'),'s'),('rot_p0.93_A2.4_deformed',A,L('回転, $p=0.93$, $A=2.4F$（変形あり）','rotating, $p=0.93$, $A=2.4F$ (deformed)'),'^')):
    t,v=rd(n);ax.plot(t,v,color=co,marker=mk,ms=4,label=lb)
for n,co,tb in (('lin_p0.70_A2.4',O,16),('lin_p0.93_A12',B,8)):
    t,v=rd(n);ax.plot(tb,1.05 if co==B else .93,marker='x',ms=8,mew=2,color=co,ls='none')
ax.plot([],[],marker='x',ms=7,mew=2,color='#666666',ls='none',label=L('直線振動の塊が破綻した時刻（目安）','linearly oscillating lump: breakdown (approx.)'))
ax.set(xlabel=L('時間 [$1/m_A$]（100 が約 8.3 ns）','Time [$1/m_A$] (100 is about 8.3 ns)'),ylabel=L('残っているエネルギー $E/E_0$','Remaining energy $E/E_0$'),ylim=(0,1.12),xlim=(0,155));ax.legend(loc='lower left',fontsize=7.6);fig.tight_layout();fig.savefig(F+'lumps.pdf');plt.close()
# --- 3 barrier
v=np.array([.1,.15,.2,.3,.4]);H=.1*np.array([.0235,.0534,.0954,.2005,.3258]);g=1/np.sqrt(1-v*v)-1
fig,ax=plt.subplots(figsize=(3.9,2.8));x=np.logspace(-2.5,-.9,20);ax.loglog(x,.47*x,color=O,label='$c\\,\\phi=0.47(\\gamma-1)$');ax.loglog(g,H,'o',color=B,ms=6,label=L('数値計算','simulation'));
for a,b,q in zip(g,H,v): ax.annotate(f'$v={q}$',(a,b),xytext=(6,-9),textcoords='offset points',fontsize=7.5,color='#666666')
ax.set(xlabel=L('塊の運動エネルギー $\\gamma-1$','Kinetic energy of the lump, $\\gamma-1$'),ylabel=L('反射に必要な $c\\,\\phi$','$c\\,\\phi$ needed for reflection'));ax.legend(loc='upper left',fontsize=8);fig.tight_layout();fig.savefig(F+'barrier.pdf');plt.close()
# --- 4 target
fig,ax=plt.subplots(figsize=(4.4,2.7));t,v=rd('target_ball');ax.plot(t,v,color=B,marker='o',ms=4,label=L('計算領域の全エネルギー','total in the domain'));t,v=rd('target_ball','in-target');ax.plot(t,v,color=O,marker='s',ms=4,label=L('標的の中','inside the target'));t,v=rd('target_ball','absorbed');ax.plot(t,v,color=A,marker='^',ms=4,label=L('吸収された分（累計）','absorbed (cumulative)'))
ax.set(xlabel=L('時間 [$1/m_A$]','Time [$1/m_A$]'),ylabel=L('割合','Fraction of initial energy'),ylim=(0,1.1));ax.legend(fontsize=7.6,loc='upper right',bbox_to_anchor=(1,1.02));fig.tight_layout();fig.savefig(F+'target.pdf');plt.close()
# --- 5 stone
fig,ax=plt.subplots(1,2,figsize=(6.3,2.7))
for T,co in ((750,A),(500,O),(300,B)):
    q=ms.f(T,.08);z=q[len(q)//2];ax[0].plot(ms.P,(q-z)/1e7,color=co,label=f'{T} K')
ax[0].set(xlabel=L('秩序変数 $P$','Order parameter $P$'),ylabel='$f(P)-f(0)$ [$10^7$ J/m$^3$]',ylim=(-3.5,3));ax[0].legend(fontsize=8);tag(ax[0],'(a) $w\\phi_s=0.08$ eV, $T_c=600$ K')
xs=np.linspace(.035,.15,13)
for Tc,co,mk in ((600,B,'o'),(900,O,'s')):
    y=np.array([ms.threshold(s,Tc) for s in xs]);ax[1].plot(xs,y,color=co,marker=mk,ms=3.5,label=f'$T_c={Tc}$ K')
    i=np.interp(-1,-y,xs);print('copy threshold',Tc,i)
ax[1].axhline(1,color='#666666',lw=.9,ls='--');(ax[1].text(.034,.9,'template of\nequal strength',va='top',fontsize=7,color='#666666') if EN else ax[1].text(.151,1.06,'同じ強さの手本',ha='right',fontsize=7.5,color='#666666'));ax[1].set(xlabel=L('魔石の強さ $w\\phi_s$ [eV]','Stone strength $w\\phi_s$ [eV]'),ylabel=L('必要な手本の強さ $\\phi_m/\\phi_s$','Template needed, $\\phi_m/\\phi_s$'),ylim=(0,4));ax[1].legend(fontsize=8);tag(ax[1],L('(b) 強める向きに写す条件','(b) copying a strengthening stone'))
fig.tight_layout();fig.savefig(F+'stone.pdf');plt.close()
