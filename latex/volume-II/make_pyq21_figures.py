import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from pathlib import Path
plt.rcParams.update({'font.size':10,'axes.labelsize':10,'axes.titlesize':11,'legend.fontsize':9,'pdf.fonttype':42,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'figure.dpi':150})
P=Path('figures'); blue='#204c60'; orange='#a76a39'; grey='#52636b'; green='#37795e'
def save(fig,name):
 fig.savefig(P/('pyq21_'+name+'.pdf'),bbox_inches='tight',pad_inches=.08); plt.close(fig)
# Constant volumes intersection
A=6007/(-1.6e-6); B=40657/(2182e-6); tt=np.exp((A*np.log(280)-B*np.log(380))/(A-B)); pp=(101325+A*np.log(tt/280))/1e6
fig,ax=plt.subplots(figsize=(5.4,3.0)); t=np.linspace(278.8,282,500); ax.axhspan(-12,0,color='0.93'); ax.axhline(0,color='0.5',lw=.7); ax.plot(t,(101325+A*np.log(t/280))/1e6,label='Solid–liquid',color=blue); ax.plot(t,(101325+B*np.log(t/380))/1e6,label='Liquid–gas',color=orange); ax.scatter([tt],[pp],color='black',zorder=5); ax.annotate(f'Formal intersection\n({tt:.3f} K, {pp:.2f} MPa)',(tt,pp),xytext=(280.85,-9.7),arrowprops={'arrowstyle':'->','lw':.8},fontsize=9); ax.set(xlim=(278.8,282),ylim=(-12,17),xlabel='Temperature (K)',ylabel='Absolute pressure (MPa)'); ax.legend(loc='upper right'); save(fig,'triple')
# X-Y topology with exact invariant coordinates. piecewise smooth-ish via straight lines; no spline overshoot.
fig,ax=plt.subplots(figsize=(8.3,6.1)); ax.set(xlim=(0,1),ylim=(298,1760),xlabel='Atomic fraction of Y',ylabel='Temperature (K)'); ax.set_xticks([0,.2,1/3,.5,2/3,.75,.9,1],['0','.20','1/3','1/2','2/3','3/4','.90','1']); ax.set_yticks([298,700,900,1000,1100,1200,1250,1450,1500,1650]); ax.tick_params(axis='both',labelsize=9)
def line(points,**kw):
 x,y=zip(*points); ax.plot(x,y,color=kw.pop('color',blue),lw=kw.pop('lw',1.3),**kw)
# Liquidus, using vertices explicitly at all invariant liquid compositions
line([(0,1650),(.10,1450),(.19,1200),(.26,1000),(.30,1100),(.5,1450),(.69,1250),(.71,1100),(.72,1200),(.86,1350),(1,1500)],lw=1.8)
# pure XY solidus/line compounds
for x,tmax in [(1/3,1100),(.5,1450),(2/3,1250),(.75,1200)]: line([(x,298),(x,tmax)],lw=1.1,color=grey)
# terminal solidus, solvus, alpha-beta boundaries
line([(0,1650),(.07,1400),(.14,1180),(.20,1000)])
line([(.20,1000),(.17,850),(.12,700)])
line([(0,900),(.05,820),(.12,700)]) # beta side of alpha+beta
line([(0,900),(.004,810),(.01,700)]) # alpha side
line([(.01,700),(.006,500),(.003,298)])
line([(1,1500),(.96,1360),(.90,1200)])
line([(.90,1200),(.925,950),(.95,700),(.98,298)])
# invariant isotherms
for l,r,t in [(.30,.50,1100),(.20,1/3,1000),(.50,.69,1250),(2/3,.75,1100),(.72,.90,1200),(.01,1/3,700)]: line([(l,t),(r,t)],color=orange,lw=1.45)
# mark exact liquid compositions and selected maximum solubilities
for x,t in [(.30,1100),(.26,1000),(.69,1250),(.71,1100),(.72,1200),(.01,700),(.2,1000),(.9,1200),(.5,1450)]: ax.plot(x,t,'o',ms=3.4,color=orange,zorder=4)
# label phase fields, compact abbreviations
for x,t,s,rot in [(.44,1645,'L',0),(.10,1300,r'$\beta+L$',0),(.035,1090,r'$\beta$',0),(.25,860,r'$\beta+C_1$',0),(.025,750,r'$\alpha+\beta$',70),(.015,485,r'$\alpha$',90),(.16,475,r'$\alpha+C_1$',0),(.415,700,r'$C_1+C_2$',0),(.312,1048,r'$C_1+L$',90),(.44,1230,r'$C_2+L$',0),(.59,1300,r'$C_2+L$',0),(.585,880,r'$C_2+C_3$',0),(.689,1170,r'$C_3+L$',90),(.71,680,r'$C_3+C_4$',90),(.735,1158,r'$C_4+L$',90),(.85,1280,r'$Y_{ss}+L$',0),(.84,790,r'$C_4+Y_{ss}$',0),(.98,1060,r'$Y_{ss}$',90)]: ax.text(x,t,s,ha='center',va='center',rotation=rot,fontsize=8.0,color='black')
for x,s in [(1/3,r'$C_1=X_2Y$'),(.5,r'$C_2=XY$'),(2/3,r'$C_3=XY_2$'),(.75,r'$C_4=XY_3$')]: ax.text(x,320,s,rotation=90,ha='right',va='bottom',fontsize=8,color=grey,backgroundcolor='white')
ax.text(.02,1700,'X-rich',fontsize=9);ax.text(.98,1700,'Y-rich',ha='right',fontsize=9);ax.grid(axis='y',alpha=.11); save(fig,'xy')
# supporting curves at eutectics, mass normalized: at left x=.21,.535,.62; right x=.91,.935,1. 
fig,axs=plt.subplots(1,2,figsize=(8.0,3.4),sharey=True)
for i,(ax,contacts) in enumerate(zip(axs,[(.21,.535,.62),(.21,.935,.915)])):
 x=np.linspace(0,1,600); l=.17-.12*x
 a,xl,b=contacts
 # all branches stay above common line. choose offsets and curvature for nonparticipating alpha at right
 ax.plot(x,l+1.25*(x-a)**2+(.18 if i else 0),color=blue,label=r'$\alpha$ (MgO-rich)')
 ax.plot(x,l+.85*(x-xl)**2,color=orange,label=r'$L$')
 ax.plot(x,l+1.8*(x-b)**2,color=green,label=r'$\beta$ (spinel)')
 ax.plot(x,l,'--',color='0.3',lw=1,label='Supporting line')
 ax.scatter([1],[l[-1]+(.22 if i==0 else 0)],marker='s',color='black',zorder=5,label=r'$\gamma$ (Al$_2$O$_3$)')
 cs=[a,xl,b] if i==0 else [b,xl,1]
 ax.scatter(cs,[.17-.12*c for c in cs],s=14,color='black',zorder=5); ax.set(xlabel=r'Mass fraction Al$_2$O$_3$',title=['Left eutectic','Right eutectic'][i],xlim=(0,1.02),ylim=(0,.95)); ax.set_yticks([])
 if i==1:
  ins=ax.inset_axes([.40,.43,.54,.48]); xx=np.linspace(.89,1,300); ll=.17-.12*xx;ins.plot(xx,ll+.85*(xx-xl)**2,color=orange);ins.plot(xx,ll+1.8*(xx-b)**2,color=green);ins.plot(xx,ll,'--',color='0.3',lw=.7);ins.scatter([b,xl,1],[.17-.12*z for z in [b,xl,1]],color='black',s=10);ins.set_xticks([.915,.935,1],['.915','.935','1'],fontsize=7);ins.set_yticks([]);ins.set_title('Contact detail',fontsize=8)
axs[0].set_ylabel('Specific Gibbs energy (arb. units)'); handles,labels=axs[0].get_legend_handles_labels();fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(.5,-.09),ncol=3,frameon=False);fig.tight_layout();save(fig,'mgo_g')
# restricted binary eutectic diagram; no quantitative y values for shifted eutectic
fig,ax=plt.subplots(figsize=(5,3.1)); ax.set(xlim=(0,1),ylim=(0,1.05),xlabel=r'Mass fraction Al$_2$O$_3$',ylabel='Temperature (schematic)');ax.set_yticks([]); ax.set_xticks([0,1],['MgO',r'Al$_2$O$_3$']); line2=lambda x,y:ax.plot(x,y,color=blue,lw=1.6)
line2([0,.22,.48,.67],[1,.85,.62,.40]);line2([.67,.83,1],[.40,.52,.70]);line2([0,.08,.17],[1,.68,.40]);line2([.17,.09,.045],[.40,.22,0]);ax.plot([.17,1],[.40,.40],color=orange,ls='--');ax.text(.49,.84,'L',ha='center');ax.text(.23,.68,r'$\alpha+L$');ax.text(.89,.48,r'$L+\gamma$',ha='center',fontsize=8);ax.text(.03,.50,r'$\alpha$',fontsize=9);ax.text(.50,.20,r'$\alpha+\gamma$',ha='center');save(fig,'mgo_supp')
# exact magnetic Carnot
fig,axs=plt.subplots(1,2,figsize=(8,3.5)); ax=axs[0]; C=1/np.log(2); a,b,c,d=3,2,np.sqrt(2),np.sqrt(7); pts=[(a,a),(b,b),(c,c/2),(d,d/2)];
for (u,v,tf,ad) in [(a,b,1,False),(b,c,1,True),(c,d,.5,False),(d,a,.5,True)]:
 m=np.linspace(u,v,101); h=m*tf*np.exp((m*m-u*u)/(2*C)) if ad else m*tf; ax.plot(m,h,color=blue,lw=1.8); i=47;ax.annotate('',(m[i+5],h[i+5]),(m[i-5],h[i-5]),arrowprops={'arrowstyle':'->','color':blue,'lw':1.4})
for (x,y),lab,off in zip(pts,'ABCD',[(6,2),(-14,4),(-11,-13),(5,-13)]):ax.scatter(x,y,color=blue,s=16);ax.annotate(lab,(x,y),xytext=off,textcoords='offset points')
ax.set(xlabel=r"$M'$ (scaled)",ylabel=r"$H'$ (scaled)",xlim=(1.15,3.35),ylim=(.48,3.35));ax.text(2.75,2.55,r'$T_H$',fontsize=9);ax.text(2.0,.82,r'$T_L$',fontsize=9)
ax=axs[1]; ss=[0,2.5,2.5,0]; tt=[1,1,.5,.5];
for i in range(4):
 j=(i+1)%4; ax.plot([ss[i],ss[j]],[tt[i],tt[j]],color=blue,lw=1.8); p=np.array([ss[i],tt[i]]);q=np.array([ss[j],tt[j]]);ax.annotate('',p+.58*(q-p),p+.42*(q-p),arrowprops={'arrowstyle':'->','color':blue,'lw':1.5});ax.scatter(*p,color=blue,s=16);ax.annotate('ABCD'[i],p,xytext=[(-12,5),(5,5),(5,-12),(-12,-12)][i],textcoords='offset points')
ax.set(xlabel=r'$S-S_A$ (scaled)',ylabel='T (scaled)',xlim=(-.35,2.85),ylim=(.35,1.15));ax.set_xticks([0,2.5],['0',r'$\Delta S$']);ax.set_yticks([.5,1],[r'$T_L$',r'$T_H$']);fig.tight_layout();save(fig,'carnot')
# 3 affine branches with positive entropy offsets common: choose gA=0, gB=-t, gC=-e, after subtraction of common affine term. stable regions via inequalities
fig,ax=plt.subplots(figsize=(4.4,3.4));ax.set(xlim=(-1,1),ylim=(-1,1),xlabel=r'$T-T_t$',ylabel=r'$E-E_t$');ax.set_xticks([0],['0']);ax.set_yticks([0],['0']);ax.plot([0,0],[-1,0],color=blue,lw=1.7);ax.plot([-1,0],[0,0],color=blue,lw=1.7);ax.plot([0,1],[0,1],color=blue,lw=1.7);ax.scatter([0],[0],color='black',s=22);ax.text(-.55,-.5,r'$\alpha$',fontsize=14);ax.text(.55,-.5,r'$\beta$',fontsize=14);ax.text(-.45,.55,r'$\gamma$',fontsize=14);ax.annotate('Three-phase point',(0,0),(.12,.72),arrowprops={'arrowstyle':'->'},fontsize=8);save(fig,'electric')
# two-state model entropy, dimensionless temperature t=kBT/Eg
fig,ax=plt.subplots(figsize=(5.2,2.7)); t=np.linspace(.025,3,400); u=1/t; ss=np.log1p(np.exp(-u))+u*np.exp(-u)/(1+np.exp(-u)); ax.plot(t,ss,color=blue,lw=1.8); ax.axhline(np.log(2),color=grey,ls='--',lw=.9,label=r'$\ln 2$ (high-temperature limit)'); ax.scatter([0],[0],color=blue,s=14);ax.set(xlim=(0,3),ylim=(0,.77),xlabel=r'$k_BT/E_g$',ylabel=r'$S/(N_e k_B)$');ax.legend(loc='lower right',frameon=False);save(fig,'two_state')
