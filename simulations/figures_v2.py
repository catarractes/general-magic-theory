import json,math,os,sys,numpy as np,matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from water_v1 import boil
plt.rcParams.update({'font.family':'Noto Sans CJK JP','font.size':8.5,'axes.edgecolor':'#9c9c9c','axes.linewidth':.7,'axes.labelcolor':'#191919','xtick.color':'#666666','ytick.color':'#666666','axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.color':'#e7e7e7','grid.linewidth':.6,'lines.linewidth':1.7,'legend.frameon':False,'mathtext.fontset':'cm','axes.unicode_minus':False,'pdf.fonttype':3})
B,O,A,Y='#257de0','#f47230','#00b894','#6a4ce2';EN=len(sys.argv)>1 and sys.argv[1]=='en'   # python3 figures_v2.py en で英語版
F='../figures/en/' if EN else '../figures/ja/'
if EN: plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8})
L=lambda ja,en: en if EN else ja
# 1 pot
Rs=np.logspace(-1.3,1.3,22);fig,ax=plt.subplots(figsize=(4.9,2.9))
for r,co,mk,yy in ((1.2,B,'o',0),(3,O,'s',0),(10,A,'^',0)):
    y=[boil(R,r) for R in Rs];ax.semilogx(Rs*10,y,color=co,marker=mk,ms=3.2);ax.text(215,y[-1],L(f'{r:g} 倍',f'{r:g}×'),va='center',fontsize=8,color='#191919')
ax.axhline(100,color=Y,ls='--',lw=1.5);ax.text(215,105,L('第2版','2nd ed.'),va='center',fontsize=8)
ax.set(xlabel=L('水の半径 [mm]','Radius of the water [mm]'),ylabel=L('沸点 [℃]（1気圧）','Boiling point at 1 atm [°C]'),ylim=(-10,110),xlim=(.45,420));ax.set_xticks([1,10,100]);ax.set_xticklabels(['1','10','100']);fig.tight_layout();fig.savefig(F+'pot.pdf');plt.close()
# 2 leak
d=[q for q in json.load(open('../data/lump_leak_results.json')) if 'windows' in q]
fig,ax=plt.subplots(1,2,figsize=(6.3,2.8))
for p,A0,co in ((.8,4.,O),(.93,16.,B)):
    q=[x for x in d if x['p']==p and x['A']==A0 and x['c']==0][0];w=q['windows'][1];s=np.abs(np.array(w['spec']))/w['E'];o=(np.arange(len(s))*.1+.05)/w['w']
    ax[0].semilogy(o,np.maximum(s,1e-24),color=co,lw=1.3,label=f'$p={p}$')
ax[0].set(xlabel=L('振動数 / 塊の回転数 $\\omega$','Frequency / rotation frequency $\\omega$'),ylabel=L('流れ出る仕事率 / エネルギー [$m_A$]','Outgoing power / energy [$m_A$]'),xlim=(0,6),ylim=(1e-23,1e-4));ax[0].legend(fontsize=8,loc='upper right');ax[0].set_title('(a)',loc='left',fontsize=9)
ax[0].annotate('$3\\omega$',(3,3e-8),ha='center',fontsize=9);ax[0].annotate('$\\omega$',(1,2e-6),ha='center',fontsize=9)
P=lambda x:sum(w['P_b']['3'] for w in x['windows'])/2/x['windows'][1]['E']
lo=[(x['p'],P(x),x) for x in d if x['windows'][1]['w']>.915 and not(x['p']==.8 and x['c']>0)];hi=[(x['p'],P(x),x) for x in d if x['windows'][1]['w']<.915]
lo.sort(key=lambda a:a[0]);ax[1].semilogy([a[0] for a in lo],[a[1] for a in lo],color=B,marker='o',ms=5,label=L('$\\omega\\simeq0.92$〜$0.94$','$\\omega=0.92$–$0.94$'));ax[1].semilogy([a[0] for a in hi],[a[1] for a in hi],color=O,marker='s',ms=5,ls='none',label=L('$\\omega\\simeq0.86$〜$0.91$','$\\omega=0.86$–$0.91$'))
y1=.0101/299792458;ax[1].axhline(y1,color='#666666',ls='--',lw=1);ax[1].text(.938,y1*1.25,L('1 秒','1 s'),ha='right',fontsize=8,color='#666666')
ax[1].set(xlabel='$p$',ylabel=L('漏れ / エネルギー [$m_A$]','Leakage / energy [$m_A$]'),ylim=(1e-12,1e-7),xlim=(.79,.94));ax[1].legend(fontsize=7.8,loc='lower left',bbox_to_anchor=(0,.02));ax[1].set_title('(b)',loc='left',fontsize=9);fig.tight_layout();fig.savefig(F+'leak.pdf');plt.close()
# 3 curse
t=np.logspace(-.5,1.5,80);fig,ax=plt.subplots(figsize=(4.4,2.7));ax.loglog(t,3.59/t,color=B);ax.axvspan(t[0],3,color=O,alpha=.13,lw=0)
ax.text(.95,.2,L('体への負担が\n大きすぎる','too much\nfor the body'),ha='center',fontsize=8);ax.axhline(4,color='#666666',ls='--',lw=1);ax.text(31,4.5,L('1日の魔力','daily output of a caster'),ha='right',fontsize=8,color='#666666')
ax.plot([3],[1.2],'o',color=B,ms=6);ax.annotate(L('3 時間、1.2 MJ','3 h, 1.2 MJ'),(3,1.2),xytext=(8,4),textcoords='offset points',fontsize=8)
ax.set(xlabel=L('かける時間 [時間]','Casting time [h]'),ylabel=L('エネルギー [MJ]','Energy [MJ]'),xlim=(t[0],t[-1]),ylim=(.1,12));ax.set_xticks([1,3,10,30]);ax.set_xticklabels(['1','3','10','30']);ax.set_yticks([.1,1,10]);ax.set_yticklabels(['0.1','1','10']);ax.minorticks_off();fig.tight_layout();fig.savefig(F+'curse.pdf');plt.close()
for a in lo+hi:print(a[0],'%.2e'%a[1],a[2]['windows'][1]['w'])
