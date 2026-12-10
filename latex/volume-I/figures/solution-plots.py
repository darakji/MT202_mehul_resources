import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from pathlib import Path
out=Path(__file__).parent
plt.rcParams.update({'font.family':'serif','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.labelcolor':'#21313C','text.color':'#21313C','axes.edgecolor':'#21313C','xtick.color':'#21313C','ytick.color':'#21313C'})
blue='#204C60'; gray='#52636B'; ink='#21313C'
R=8.314
T=np.linspace(1336,2042,401)
ka=np.exp(2955*4.1858*(1-T/1336)/(R*T));kb=np.exp(4700*4.1858*(1-T/2042)/(R*T)); xl=(1-ka)/(kb-ka); xs=kb*xl
fig,ax=plt.subplots(figsize=(5.8,3.7));ax.plot(xl,T,color=blue,label='Liquidus');ax.plot(xs,T,color=gray,ls='--',label='Solidus');ax.plot([.596794758,.697406348],[1800,1800],color=ink,lw=1);ax.scatter([.596794758,.697406348],[1800,1800],color=ink,s=16,zorder=4);ax.text(.26,1930,'Liquid');ax.text(.68,1490,'Solid');ax.annotate('Solid + liquid',xy=(.65,1800),xytext=(.17,1830),arrowprops=dict(arrowstyle='-',color=gray,lw=.8),fontsize=9);ax.set(xlim=(0,1),ylim=(1290,2090),xlabel=r'$x_{\rm Pt}$ (mole fraction)',ylabel='Temperature (K)');ax.legend(loc='upper left',frameon=False);fig.tight_layout();fig.savefig(out/'au-pt.pdf');plt.close(fig)
x=np.linspace(.000001,.999999,1500)
def g(x,t): return x*(1-x)+t/2*(x*np.log(x)+(1-x)*np.log(1-x))
fig,ax=plt.subplots(figsize=(6.3,3.5))
for t,ls in [(.4,':'),(.7,'-'),(1.0,'--'),(1.4,'-.')]:ax.plot(x,g(x,t),color=blue if t==.7 else gray,ls=ls,label=f'$T/T_c={t:g}$')
ax.axhline(0,color=ink,lw=.6,ls='--');ax.set(xlim=(0,1),xlabel=r'$x_B$',ylabel=r'$\Delta g_{\rm mix}/\Omega$');ax.legend(frameon=False,ncol=4,loc='lower center',bbox_to_anchor=(.5,1.005),fontsize=9);fig.tight_layout();fig.savefig(out/'regular-curves.pdf');plt.close(fig)
t=.7;b=brentq(lambda x:1-2*x+t/2*np.log(x/(1-x)),1e-10,.499);s=(1-np.sqrt(1-t))/2
fig,ax=plt.subplots(figsize=(6.3,3.6));ax.plot(x,g(x,t),color=blue);ax.plot([b,1-b],[g(b,t),g(b,t)],color=ink,lw=1.4);ax.scatter([b,1-b],g(np.array([b,1-b]),t),color=ink,zorder=4,label='Binodal');ax.scatter([s,1-s],g(np.array([s,1-s]),t),facecolors='white',edgecolors=ink,zorder=4,label='Spinodal');ax.set(xlim=(0,1),xlabel=r'$x_B$',ylabel=r'$\Delta g_{\rm mix}/\Omega$');ax.legend(frameon=False,loc='lower center',bbox_to_anchor=(.5,1.005),ncol=2);fig.tight_layout();fig.savefig(out/'regular-tangent.pdf');plt.close(fig)
xx=np.linspace(1e-6,.499999,600);tb=2*(1-2*xx)/np.log((1-xx)/xx);xx=np.r_[0,xx,.5,1-xx[::-1],1];tb=np.r_[0,tb,1,tb[::-1],0];ts=4*xx*(1-xx)
fig,ax=plt.subplots(figsize=(6.3,3.8));ax.plot(xx,tb,color=blue,label='Binodal');ax.plot(xx,ts,color=gray,ls='--',label='Spinodal');ax.plot([b,1-b],[t,t],color=ink,lw=.9);ax.scatter([b,1-b],[t,t],color=ink,s=15);ax.scatter([.5],[1],color=ink,s=15);ax.text(.51,1.02,'Critical point',fontsize=10);ax.text(.5,1.12,'Single solution',ha='center');ax.text(.5,.46,'Two-phase equilibrium',ha='center');ax.set(xlim=(0,1),ylim=(0,1.23),xlabel=r'$x_B$',ylabel=r'$T/T_c$');ax.legend(frameon=False,loc='lower right');fig.tight_layout();fig.savefig(out/'regular-phase.pdf');plt.close(fig)
