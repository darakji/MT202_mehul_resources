import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
out=Path(__file__).resolve().parent/'figures'
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':11,'legend.fontsize':9,'pdf.fonttype':42})
blue='#204C60'; orange='#B87948'; grey='#52636B'
def save(fig,name):
    fig.savefig(out/name,bbox_inches='tight',pad_inches=.12); plt.close(fig)
T=np.linspace(270,345,301); ds=.097*96485/298; sB=20.; drop=ds*20
fig,ax=plt.subplots(figsize=(5.5,2.6)); ax.plot(T,-sB*(T-298)/1000,color=blue,label='BCC, zero field'); ax.plot(T,(-sB*(T-298)-drop)/1000,color=blue,ls='--',label='BCC, applied field'); ax.plot(T,-(sB+ds)*(T-298)/1000,color=orange,label='HCP, either field');
for t in [298,318]:
    y=-(sB+ds)*(t-298)/1000; ax.scatter(t,y,color=grey,s=18,zorder=3); ax.axvline(t,color=grey,ls=':',lw=.8); ax.annotate(f'{t} K'+(' (illustrative)' if t==318 else ''),(t,y),xytext=(5,14) if t==298 else (-10,-31),textcoords='offset points',fontsize=8,ha='left' if t==298 else 'right',arrowprops={'arrowstyle':'-','color':grey,'lw':.6})
ax.set(xlabel='Temperature (K)',ylabel='Relative mu (kJ/mol)'); ax.legend(loc='upper right',frameon=False); save(fig,'pyq22_fe.pdf')
# E-rho cycle with S=ln(T)-rho^2/2. A=(3,2), B=(2,2), C=(sqrt(4-2ln2),1), D=(sqrt(9-2ln2),1).
A=3.; B=2.; C=np.sqrt(B*B-2*np.log(2)); D=np.sqrt(A*A-2*np.log(2)); sa=np.log(2)-A*A/2; sb=np.log(2)-B*B/2
fig,(ax,ay)=plt.subplots(1,2,figsize=(8,3.1),gridspec_kw={'width_ratios':[1.2,1]})
legs=[(np.linspace(A,B,100),lambda r: np.full_like(r,2.)),(np.linspace(B,C,100),lambda r:2*np.exp((r*r-B*B)/2)),(np.linspace(C,D,100),lambda r:np.ones_like(r)),(np.linspace(D,A,100),lambda r:np.exp((r*r-D*D)/2))]
for r,tfn in legs:
    e=r*tfn(r); ax.plot(r,e,color=blue,lw=1.8); i=48; ax.annotate('',xy=(r[i+5],e[i+5]),xytext=(r[i-5],e[i-5]),arrowprops={'arrowstyle':'->','color':blue,'lw':1.5})
for n,r,t,offset in [('A',A,2,(5,2)),('B',B,2,(-13,7)),('C',C,1,(-12,8)),('D',D,1,(5,-14))]:
    ax.scatter(r,r*t,color=grey,s=14); ax.annotate(n,(r,r*t),xytext=offset,textcoords='offset points')
ax.set(xlabel='Total polarization (scaled)',ylabel='Electric field (scaled)',xlim=(1.35,3.24),ylim=(1.25,6.5)); ax.text(2.65,5.1,'$T_H$',color=grey); ax.text(2.2,1.65,'$T_L$',color=grey)
pts=[(sa,2),(sb,2),(sb,1),(sa,1),(sa,2)]
for (x,y),(xx,yy) in zip(pts,pts[1:]):
    ay.plot([x,xx],[y,yy],color=blue,lw=1.8); ay.annotate('',xy=(x+.62*(xx-x),y+.62*(yy-y)),xytext=(x+.38*(xx-x),y+.38*(yy-y)),arrowprops={'arrowstyle':'->','color':blue,'lw':1.5})
for n,(x,y),off in zip('ABCD',pts, [(-12,6),(6,6),(6,-13),(-12,-13)]): ay.scatter(x,y,color=grey,s=14); ay.annotate(n,(x,y),xytext=off,textcoords='offset points')
ay.set(xlabel='Entropy (scaled)',ylabel='Temperature (scaled)',xlim=(sa-.45,sb+.45),ylim=(.7,2.3),yticks=[1,2],yticklabels=['$T_L$','$T_H$'],xticks=[sa,sb],xticklabels=['$S_A$','$S_B$']); fig.tight_layout(); save(fig,'pyq22_carnot.pdf')
# ideal BCC activity at xB=.01; use g_BCC pure linear baseline, FCC from delta h and entropy
T=np.linspace(830,1050,300); R=8.314; h=800.; T0=900.; x=.01; s0=2.; gB=-s0*(T-T0); gF=gB+h*(1-T/T0); gMix=gB+R*T*np.log1p(-x); Tc=1/(1/T0+R/h*np.log1p(-x));
fig,ax=plt.subplots(figsize=(5.5,2.6)); ax.plot(T,gB,color=blue,ls='--',label='Pure BCC'); ax.plot(T,gMix,color=blue,label='BCC, 1% B'); ax.plot(T,gF,color=orange,label='Pure FCC');
for t in (T0,Tc):
    y=-s0*(t-T0)+h*(1-t/T0); ax.scatter(t,y,s=18,color=grey,zorder=3); ax.axvline(t,color=grey,ls=':',lw=.8); ax.annotate(f'{t:.1f} K',(t,y),xytext=(4,18),textcoords='offset points',fontsize=8,arrowprops={'arrowstyle':'-','color':grey,'lw':.6})
ax.set(xlabel='Temperature (K)',ylabel='Relative $\\mu_A$ (J/mol)'); ax.legend(frameon=False); save(fig,'pyq22_impurity.pdf')
assert abs((np.log(2)-B*B/2)-(-C*C/2))<1e-12
assert abs((np.log(2)-A*A/2)-(-D*D/2))<1e-12
assert abs(h*(1-Tc/T0)-R*Tc*np.log1p(-x))<1e-8
