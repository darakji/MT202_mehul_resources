import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from pathlib import Path
from scipy.optimize import brentq
P=Path('figures'); P.mkdir(exist_ok=True)
blue='#204c60'; rust='#b46a42'; gray='#666666'; green='#397c65'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':9,'lines.linewidth':1.6,'pdf.fonttype':42,'figure.dpi':130,'axes.grid':False})
def save(fig,n):
    fig.tight_layout(pad=1.1); fig.savefig(P/(n+'.pdf'),bbox_inches='tight',pad_inches=.10); plt.close(fig)
def axlabels(ax,x,y): ax.set(xlabel=x,ylabel=y)
# MgSO4, plot on both composition scales
V=lambda m:1000.21+34.96*(m-.07)**2
v=lambda m:69.92*(m-.07)
m=np.linspace(0,.25,200); x=m/(55.51+m)
fig,axs=plt.subplots(2,2,figsize=(7.0,4.9))
for j,(z,lab) in enumerate([(m,'Molality (mol/kg)'),(x,'Mole fraction MgSO$_4$')]):
 for i,(f,yl) in enumerate([(V,'Volume (cm$^3$)'),(v,'Partial molar volume (cm$^3$/mol)')]):
  a=axs[i,j];a.plot(z,f(m),color=blue);a.axhline(V(0) if i==0 else 0,color=gray,ls='--',lw=.8);axlabels(a,lab,yl);a.ticklabel_format(useOffset=False,axis='y');a.xaxis.set_major_locator(MaxNLocator(5))
save(fig,'mg')
ms=.351*V(0)/120.37; xs=ms/(55.51+ms); m=np.linspace(0,7,300); m1=m[m<=ms];m2=np.r_[ms,m[m>ms]]
fig,a=plt.subplots(figsize=(5.8,3.2)); a.plot(m1/(55.51+m1),V(m1),color=blue,label='Single liquid (fit)');a.plot(m2/(55.51+m2),V(ms)+120.37/2.66*(m2-ms),color=green,label='Total liquid + solid');a.plot(m2/(55.51+m2),np.full_like(m2,V(ms)),color=gray,ls='--',label='Liquid only');a.axvline(xs,color=rust,ls=':');a.text(xs+.003,1020,'Saturation (assumed)',rotation=90,va='bottom',color=rust,fontsize=8);axlabels(a,'Overall mole fraction MgSO$_4$','Volume (cm$^3$)');a.legend(fontsize=8);save(fig,'mgsat')
# ideal AuPt calculate two phase compositions from equal potentials
R=8.314; ts=np.linspace(1336,2042,240); ka=np.exp(2955*4.1858/R*(1/ts-1/1336));kp=np.exp(4700*4.1858/R*(1/ts-1/2042));xl=(1-ka)/(kp-ka);xs2=kp*xl
fig,a=plt.subplots(figsize=(5.6,3.7));a.plot(xl,ts,color=blue,label='Liquidus');a.plot(xs2,ts,color=rust,label='Solidus');a.fill_betweenx(ts,xl,xs2,color=blue,alpha=.08);a.plot([.59679,.69741],[1800,1800],'o--',color=gray,ms=3);a.text(.36,1800,'1800 K',va='center');a.text(.17,1870,'L');a.text(.81,1470,'Solid');a.text(.54,1705,'L + solid',rotation=42,fontsize=8);axlabels(a,'Pt mole fraction','Temperature (K)');a.legend(loc='upper left');a.set_xlim(0,1);save(fig,'aupt')
# ternary (A lower left B lower right C top)
fig,a=plt.subplots(figsize=(5,3.8));corners=np.array([[0,0],[1,0],[.5,3**.5/2]]);a.plot(*np.vstack([corners,corners[0]]).T,color=gray);a.text(-.035,-.04,'A');a.text(1.02,-.04,'B');a.text(.5,.90,'C',ha='center');comps=np.array([[.1,.1,.8],[.5,.25,.25],[.9,.05,.05],[.6,.2,.2]]);pts=comps@corners;a.fill(*pts[:3].T,color=blue,alpha=.10);a.plot(*np.vstack([pts[:3],pts[0]]).T,color=blue);a.scatter(*pts[:3].T,color=blue,s=20);a.scatter(*pts[3],color=rust,s=34,zorder=4);offsets=[(5,7),(5,8),(-9,6),(7,-15)];labs=[r'$\alpha$',r'$\beta$',r'$\gamma$','$z$'];
for xy,off,lab in zip(pts,offsets,labs):a.annotate(lab,xy,xytext=off,textcoords='offset points')
a.set_aspect('equal');a.axis('off');save(fig,'ternary')
fig,a=plt.subplots(figsize=(5,3));x=np.linspace(0,.15,100);a.plot(x,1/(1+.8*np.log(1-x)),color=blue);a.text(.018,1.09,'$L_A+s$',fontsize=10);a.text(.095,.985,'$s$',fontsize=10);a.plot([0,0],[1,1.16],color=rust,lw=2);a.scatter([0],[1],color=blue,zorder=5);a.set(xlim=(-.004,.15),ylim=(.96,1.16),xlabel='B mole fraction',ylabel='$T/T_{m,A}$');a.text(.008,1.14,'Pure A liquid at $x_B=0$',fontsize=8);save(fig,'solidus')
# AlZn common tangent, use x as atomic fraction with illustrative curves
fig,axs=plt.subplots(1,2,figsize=(7.1,3.05));x=np.linspace(0,1,1000)
for a,title in zip(axs,['381 °C: eutectic','277 °C: monotectoid']):
 a.axhline(0,color=gray,ls='--',lw=1);a.set(xlim=(0,1),ylim=(-.04,.42),xlabel='Zn atomic fraction',ylabel='$g$ relative to tangent');a.set_yticks([]);a.set_title(title,fontsize=10)
for xx,label,c,coef in [(.67,'FCC',blue,2),(.887,'L',rust,3),(.972,'HCP',green,10)]:
 axs[0].plot(x,coef*(x-xx)**2,color=c,label=label);axs[0].plot(xx,0,'o',color=c,ms=4)
axs[0].set_xticks([0,.67,.887,.972,1],['0','.670','.887','.972','1'],rotation=60);axs[0].legend(fontsize=8,loc='upper left')
axs[1].plot(x,10*(x-.165)**2*(x-.59)**2,color=blue,label='FCC');axs[1].plot(x,5*(x-.984)**2,color=green,label='HCP');axs[1].plot(x,.15+1.5*(x-.85)**2,color=rust,ls=':',label='L (unstable)');axs[1].scatter([.165,.59,.984],[0,0,0],color=[blue,blue,green],s=15,zorder=4);axs[1].set_xticks([0,.165,.59,.984],['0','.165','.590','.984'],rotation=45);axs[1].legend(fontsize=8,loc='upper left');save(fig,'alzn_g')
# redraw AlZn original topology and suppressed
fig,axs=plt.subplots(1,2,figsize=(7.2,3.5));
for a,supp in zip(axs,[False,True]):
 a.plot([0,.2,.4,.6,.887],[660.45,580,520,465,381],color=blue);a.plot([0,.17,.4,.6,.67],[660.45,545,465,420,381],color=blue);a.plot([.887,1],[381,419.58],color=blue);a.plot([.972,1],[381,419.58],color=blue);a.hlines(381,.67,.972,color=blue);a.plot([.972,.984,1],[381,277,0],color=blue);a.text(.42,610,'L');a.text(.15,460,'FCC');a.text(.43,485,'FCC+L',fontsize=8);a.text(.82,330,'FCC+HCP',ha='center',fontsize=8);a.set(xlim=(0,1),ylim=(0,720),xlabel='Zn atomic fraction',ylabel='Temperature (°C)');a.set_title('Miscibility suppressed' if supp else 'Original topology',fontsize=10)
 if not supp:
  a.plot([0,.02,.06,.10,.165],[0,115,195,240,277],color=blue);a.plot([.165,.24,.35,.42,.51,.59],[277,320,346,351.5,330,277],color=blue);a.plot([.59,.67],[277,381],color=blue);a.hlines(277,.165,.984,color=blue);a.text(.37,294,'FCC$_1$+FCC$_2$',fontsize=7,ha='center');a.text(.44,120,'FCC$_1$+HCP',fontsize=8)
 else:
  a.plot([.67,.6,.52,.38,.22,.07,.0],[381,320,260,190,130,50,0],color=rust,ls='--');a.text(.43,140,'FCC+HCP',fontsize=8);a.text(.2,260,'FCC',fontsize=8)
save(fig,'alzn_supp')
# pressure composition
fig,axs=plt.subplots(1,2,figsize=(7.1,3.3));x=np.linspace(0,1,200);a=axs[0];a.plot(x,.66*(1-x)+.24*x,color=blue,label='Bubble');a.plot(x,1/((1-x)/.66+x/.24),color=rust,label='Dew');a.plot([.37143,.61905],[.4,.4],'o--',color=gray,ms=3);a.axvline(.5,color=gray,lw=.7,ls=':');a.text(.48,.60,'Liquid');a.text(.23,.20,'Gas');a.text(.38,.433,'L+g',fontsize=8);a.set(xlabel='Toluene mole fraction',ylabel='Pressure (bar)',ylim=(0,.75),xlim=(0,1));a.legend(fontsize=8,loc='upper right');a=axs[1];pc,pd=.6,.3;yi=pd/(pc+pd);u=np.linspace(0,yi,100);w=np.linspace(yi,1,100);a.plot(u,pc/(1-u),color=blue);a.plot(w,pd/w,color=blue);a.hlines(pc+pd,0,1,color=blue);a.plot([0,0],[pc,1.12],color=blue);a.plot([1,1],[pd,1.12],color=blue);a.text(.51,1.02,'$L_C+L_D$',ha='center');a.text(.45,.23,'g');a.text(.07,.72,'$L_C+g$',fontsize=8);a.text(.75,.67,'$g+L_D$',fontsize=8);a.text(yi+.015,.91,'$p_I$',fontsize=8);a.scatter([yi],[pc+pd],s=15,color=rust,zorder=3);a.set(xlim=(-.015,1.015),ylim=(0,1.15),xlabel='D mole fraction',ylabel='Pressure (arbitrary units)');save(fig,'px')
# defect
fig,a=plt.subplots(figsize=(4.8,2.7));x=np.linspace(-2,0,100);a.plot(x,-x,color=blue);a.plot([0],[0],'o',color=blue);a.annotate('Zn metal',xy=(0,0),xytext=(-.65,.63),arrowprops={'arrowstyle':'-','color':gray});a.plot([-1.25],[1.25],'o',color=rust);a.annotate('ZnS (illustrative)',xy=(-1.25,1.25),xytext=(-1.95,1.46),arrowprops={'arrowstyle':'-','color':gray});a.set(xlabel='$\u0394\u03bc_{Zn}$ (eV)',ylabel='Change in defect energy (eV)',xlim=(-2.1,.1),ylim=(-.1,2.2));save(fig,'zn')
# hulls, tables
main=[('X',0,0),('X4Y',1/5,-1.8/5),('X3Y',1/4,-2.5/4),('X2Y',1/3,-2.6/3),('XY',1/2,-3/2),('XY2',2/3,-2.2/3),('XY3',3/4,-2/4),('XY4',4/5,-1.875/5),('Y',1,0)]
vo=[('V',0,0),('V7O3',.3,-.5),('VO',.5,-2.3),('V2O3',3/5,-2.5),('V3O5',5/8,-2.2),('VO2',2/3,-2.5),('V2O5',5/7,-2.3),('V3O10',10/13,-1.4),('O',1,0)]
cd=[('C',0,0),('C5D',1/6,-1.7/6),('C4D',1/5,-2.2/5),('C3D',1/4,-2.25/4),('C4D3',3/7,-2.4/7),('C2D',1/3,-2.45/3),('CD',.5,-3/2),('CD3',.75,-1.5/4),('CD2',2/3,-2.1/3),('C3D4',4/7,-2.85/7),('CD4',.8,-1.7/5),('D',1,0)]
ann=[('X',0,0),('X6Y',1/7,-1),('X4Y',.2,-1.5),('X3Y (alpha)',.25,-2.7),('X3Y (beta)',.25,-3),('X2Y',1/3,-3.5),('X4Y3',3/7,-4),('XY (gamma)',.5,-4.4),('XY (delta)',.5,-5),('XY (epsilon)',.5,-4.8),('X3Y4',4/7,-4),('X2Y3',3/5,-4.2),('XY2',2/3,-3),('XY3',.75,-2),('Y',1,0)]
# spreadsheet read manually verified distinct alternate data
sheet=[('X',0,0),('X6Y',1/7,-1),('X4Y',.2,-1.5),('X3Y (alpha)',.25,-2.7),('X3Y (beta)',.25,-3),('X2Y',1/3,-3.5),('X4Y3',3/7,-4),('XY (gamma)',.5,-5),('XY (delta)',.5,-4.8),('XY (epsilon)',.5,-4),('X3Y4',4/7,-4.2),('X2Y3',.6,-3),('XY2',2/3,-2),('XY3',.75,0),('Y',1,0)]
def hull(data):
 d={}
 for p in data:
  if p[1] not in d or p[2]<d[p[1]][2]:d[p[1]]=p
 h=[]
 for p in sorted(d.values(),key=lambda p:p[1]):
  while len(h)>1 and (h[-1][2]-h[-2][2])/(h[-1][1]-h[-2][1]) >= (p[2]-h[-1][2])/(p[1]-h[-1][1])-1e-10:h.pop()
  h.append(p)
 return h
def plot_hull(data,name,el):
 h=hull(data); hx=[p[1] for p in h]; he=[p[2] for p in h]; print(name,'vertices',h,'slopes',np.diff(he)/np.diff(hx));
 # independent support-line test
 for a,b in zip(h,h[1:]):
  slope=(b[2]-a[2])/(b[1]-a[1]); assert all(p[2]>=a[2]+slope*(p[1]-a[1])-1e-8 for p in data)
 fig,ax=plt.subplots(figsize=(6,3.4));ax.plot(hx,he,color=green,label='Lower hull',lw=1.8)
 for n,z,e in data:
  stable=abs(e-np.interp(z,hx,he))<1e-8;ax.scatter(z,e,color=green if stable else rust,s=18,zorder=4)
  # label stable vertices only in crowded cases; table carries identities of all candidates
  if stable:ax.annotate(n,(z,e),xytext=(2,-13 if z not in [0,1] else 7),textcoords='offset points',fontsize=8,ha='center')
  elif name=='hull_ann' and ('X3Y (' in n or 'XY (' in n):
   offsets={'X3Y (alpha)':(-32,10),'XY (gamma)':(32,14),'XY (epsilon)':(-37,8)}
   ax.annotate(n,(z,e),xytext=offsets[n],textcoords='offset points',fontsize=7,ha='center',arrowprops={'arrowstyle':'-','lw':.6,'color':gray})
 ax.set(xlim=(-.04,1.04),xlabel=f'{el} atomic fraction',ylabel='Formation energy (eV/atom)');lo=min(he);ax.set_ylim(lo-.17*abs(lo),.14*abs(lo));ax.legend(loc='upper center',fontsize=8);save(fig,name)
 with open(P/(name+'_table.tex'),'w') as f:
  f.write(r'\begin{center}\small\begin{tabular}{lrrr}\toprule Compound & $x$ & $h$ (eV/atom) & $h-h_{hull}$\\\midrule'+'\n')
  for n,z,e in sorted(data,key=lambda p:(p[1],p[2])):f.write(f'{n} & {z:.5f} & {e:.5f} & {max(0,e-np.interp(z,hx,he)):.5f} '+r'\\'+'\n')
  f.write(r'\bottomrule\end{tabular}\end{center}')
 return h
for d,n,e in [(main,'hull_main','Y'),(vo,'hull_vo','O'),(cd,'hull_cd','D'),(ann,'hull_ann','Y'),(sheet,'hull_sheet','Y')]: plot_hull(d,n,e)
for n,x,h in cd:
 if 0<x<1: print(n, -h/(8.617333262e-5*(-x*np.log(x)-(1-x)*np.log(1-x))))
print('Mg saturation',ms,xs,V(ms),'max conc',120.37/(2*np.sqrt(34.96*(1000.21+34.96*.07**2))-2*34.96*.07))
# Annex Q1: one admissible piecewise-linear diagram (assumed unreported anchors)
def phase_ax(a,yl,lo,hi):
 a.set(xlim=(0,1),ylim=(lo,hi),xlabel=yl,ylabel='Temperature (K)');a.set_xticks(np.linspace(0,1,6));
def line(a,points,c=blue,**kw):a.plot(*np.asarray(points).T,color=c,**kw)
def lab(a,x,y,t,**kw):a.text(x,y,t,ha='center',va='center',fontsize=8,**kw)
fig,a=plt.subplots(figsize=(7.5,4.7));phase_ax(a,'Y atomic fraction',298,1700)
# liquidus nodes
line(a,[(0,1650),(.10,1450),(.19,1200),(.26,1000),(.30,1100),(.5,1450),(.70,1250),(.71,1100),(.72,1200),(1,1500)])
# solids and invariant intervals
line(a,[(0,1650),(.07,1400),(.14,1180),(.20,1000)]);line(a,[(1,1500),(.90,1200)]);line(a,[(.90,1200),(.92,1000),(.96,700),(1,298)])
for x,T in [(1/3,1100),(.5,1450),(2/3,1250),(.75,1200)]:line(a,[(x,298),(x,T)],c=gray)
for l,r,T in [(.30,.5,1100),(.20,1/3,1000),(.5,.70,1250), (2/3,.75,1100),(.72,.90,1200),(.01,1/3,700)]:a.hlines(T,l,r,color=blue,lw=1.2)
# X polymorphs and solvi
line(a,[(0,900),(.01,700)]);line(a,[(0,900),(.12,700)]);line(a,[(.20,1000),(.17,850),(.12,700)]);line(a,[(0,298),(.01,700)]);
lab(a,.53,1590,'L');lab(a,.59,1310,'L+XY');lab(a,.85,1285,r'$L+Y_s$');lab(a,.13,1300,r'$L+\beta$');lab(a,.42,1230,'L+XY');lab(a,.06,1035,r'$\beta$');lab(a,.265,870,r'$\beta+X_2Y$');lab(a,.06,540,r'$\alpha+X_2Y$');lab(a,.035,785,r'$\alpha+\beta$',rotation=-50);lab(a,.41,610,r'$X_2Y+XY$',rotation=90);lab(a,.585,760,r'$XY+XY_2$',rotation=90);lab(a,.709,690,r'$XY_2+XY_3$',rotation=90);lab(a,.845,560,r'$XY_3+Y_s$',rotation=90);lab(a,.97,1080,r'$Y_s$',rotation=90);lab(a,.40,1150,r'$L+\beta$',fontsize=7) if False else None
for x,t,n in [(1/3,1100,'$X_2Y$'),(.5,1450,'$XY$'),(2/3,1250,'$XY_2$'),(.75,1200,'$XY_3$')]:a.annotate(n,(x,298),xytext=(0,-23),textcoords='offset points',ha='center',fontsize=8)
a.set_xlabel('Y atomic fraction (compound positions labelled below)',labelpad=24);save(fig,'ann1')
# Annex Q3 invariant Gibbs curves with common per-mass reference
fig,axs=plt.subplots(1,2,figsize=(7.1,3.1));x=np.linspace(0,1,1200)
for a,title,contacts in [(axs[0],'Left eutectic',[(.20,'MgO ss',blue),(.53,'L',rust),(.62,'Spinel ss',green)]),(axs[1],'Right eutectic',[(.92,'Spinel ss',green),(.93,'L',rust),(1,'Al$_2$O$_3$',blue)])]:
 a.axhline(0,color=gray,ls='--',lw=.8)
 for xx,n,c in contacts:
  a.plot(x,4*(x-xx)**2,color=c,label=n);a.scatter([xx],[0],color=c,s=15,zorder=5)
 if a is axs[0]:a.plot(x,.12+3*(x-1)**2,color=gray,ls=':',label='Al$_2$O$_3$ (above)');a.set(xlim=(0,1),ylim=(-.03,.7))
 else:a.plot(x,.12+2*(x-.15)**2,color=gray,ls=':',label='MgO ss (above)');a.set(xlim=(.75,1.015),ylim=(-.002,.12))
 a.set(title=title,xlabel='Al$_2$O$_3$ mass fraction',ylabel='Specific $g$ relative to tangent');a.set_yticks([]);a.legend(fontsize=7,loc='upper center')
save(fig,'ann3_g')
fig,a=plt.subplots(figsize=(5.8,3.4));a.set(xlim=(0,1),ylim=(1100,2900),xlabel='Al$_2$O$_3$ mass fraction',ylabel='Temperature (°C)');line(a,[(0,2800),(.23,2470),(.55,1900),(1,2070)]);line(a,[(0,2800),(.10,2280),(.16,1900)]);line(a,[(.95,1900),(1,2070)]);a.hlines(1900,.16,.95,color=blue);line(a,[(.16,1900),(.06,1500),(0,1100)],c=gray,ls='--');line(a,[(.95,1900),(.99,1400),(1,1100)],c=gray,ls='--');lab(a,.5,2600,'L');lab(a,.29,2210,'MgO ss + L');lab(a,.79,1970,'L + alumina',fontsize=7) if False else None;lab(a,.55,1480,'MgO ss + alumina');lab(a,.065,2060,'MgO ss',rotation=90);a.annotate('L + alumina',xy=(.82,1970),xytext=(.74,2160),arrowprops={'arrowstyle':'-','color':gray},fontsize=8,ha='center');save(fig,'ann3_supp')
# Annex Q4 corrected topology using monotectic, not a true second eutectic
fig,a=plt.subplots(figsize=(6.6,4));phase_ax(a,'B mole fraction',1200,2100)
line(a,[(0,1900),(.4,1600),(.45,1550),(.5,1700)]);line(a,[(.95,1700),(1,1750)]);xx=np.linspace(.5,.95,120);yy=2000-300*((xx-.725)/.225)**2;a.plot(xx,yy,color=blue);a.hlines(1700,.5,1,color=blue);a.hlines(1600,0,.4,color=blue);a.hlines(1550,.3,1,color=blue);a.hlines(1500,.3,1,color=blue);line(a,[(.3,1200),(.3,1600)],c=gray)
lab(a,.27,1990,'L');lab(a,.725,1840,'$L_1+L_2$');lab(a,.18,1690,'A+L');lab(a,.72,1625,r'$L_1+\gamma$');lab(a,.68,1525,r'$C+\gamma$');lab(a,.67,1350,r'$C+\beta$');lab(a,.15,1380,'A+C');a.annotate(r'$L_2+\gamma$',xy=(.986,1713),xytext=(.88,1780),fontsize=8,ha='center',arrowprops={'arrowstyle':'-','color':gray});lab(a,.32,1575,'C+L',rotation=0);a.annotate('monotectic, not eutectic',(0.74,1700),xytext=(.70,2040),arrowprops={'arrowstyle':'-','color':gray},fontsize=8,ha='center');save(fig,'ann4')
fig,axs=plt.subplots(1,2,figsize=(7,3.2));x=np.linspace(0,1,500)
a=axs[0];a.plot(x,(x-.4)**2,color=rust,label='L');a.hlines(0,0,.4,color=gray,ls='--');q=.45+.05*(1600-1550)/150; gq=(q-.4)**2; gg=gq+2*(q-.4)*(1-q);a.plot([q,1],[gq,gg],color=gray,ls='--');a.scatter([0,.3,1,1],[0,0,gg,.25],c=[blue,green,blue,gray]);a.text(.02,.018,'A');a.text(.3,.018,'C');a.text(.94,gg+.015,r'$\gamma$');a.text(.94,.26,r'$\beta$');a.set(title='1600 K: peritectic model',xlabel='B mole fraction',ylabel='Relative $g$',ylim=(-.04,.4));a.legend(fontsize=8,loc='upper left')
a=axs[1];a.plot(x,(x-.5)**2*(x-.95)**2,color=rust,label='L');a.hlines(0,.5,1,color=gray,ls='--');q=.4*(1900-1700)/300; f=lambda u:(u-.5)**2*(u-.95)**2; fp=lambda u:2*(u-.5)*(u-.95)*(2*u-1.45);ga=f(q)-q*fp(q);a.plot([0,q],[ga,f(q)],color=gray,ls='--');a.scatter([0,.3,1,1],[ga,.16,0,.09],c=[blue,green,blue,gray]);a.annotate('A',(0,ga),xytext=(12,4),textcoords='offset points');a.text(.31,.17,'C (unstable)');a.text(.96,.008,r'$\gamma$');a.text(.96,.10,r'$\beta$');a.set(title='1700 K: monotectic model',xlabel='B mole fraction',ylabel='Relative $g$',ylim=(-.02,.24));a.legend(fontsize=8);save(fig,'ann4_g')
# Annex Q6, one admissible schematic
fig,a=plt.subplots(figsize=(7.5,4.8));phase_ax(a,'B atomic fraction',298,2400)
line(a,[(0,1500),(.05,1200),(.08,1250),(.16,1350),(1/3,1700),(.42,1550),(.5,1650),(.73,1400),(.8,1300),(1,2300)])
for x,t in [(1/8,1250),(2/9,1350),(1/3,1700),(2/3,1400)]:line(a,[(x,298),(x,t)],c=gray)
# AB solidus and solvus
line(a,[(.47,298),(.47,1500),(.48,1550),(.5,1650),(.53,1400),(.53,298)],c=blue)
for l,r,t in [(0,.125,1200),(.08,2/9,1250),(.16,1/3,1350),(1/3,.48,1550),(.53,.73,1400),(2/3,.90,1300),(2/3,1,1190)]:a.hlines(t,l,r,color=blue)
line(a,[(.90,1300),(1,2300)]);line(a,[(.90,1300),(.95,1190)]);line(a,[(1,1750),(.95,1190)]);
lab(a,.41,2110,'L');lab(a,.89,1600,r'$L+\gamma$');lab(a,.62,1490,'L+AB');lab(a,.08,1830,'L');lab(a,.06,1390,'L+A',fontsize=7) if False else None;lab(a,.40,1110,'$A_2B+AB$',rotation=90);lab(a,.60,850,'$AB+AB_2$',rotation=90);lab(a,.81,850,r'$AB_2+\beta$',rotation=90);lab(a,.83,1240,r'$AB_2+\gamma$');lab(a,.96,1610,r'$\gamma$',rotation=90);lab(a,.97,1280,r'$\gamma+\beta$',rotation=90);lab(a,.5,800,'AB ss',rotation=90);lab(a,.065,720,'A+$A_7B$',rotation=90);lab(a,.17,720,'$A_7B+A_7B_2$',rotation=90);lab(a,.28,720,'$A_7B_2+A_2B$',rotation=90)
for x,n in [(1/8,'$A_7B$'),(2/9,'$A_7B_2$'),(1/3,'$A_2B$'),(.5,'AB'),(2/3,'$AB_2$')]:a.annotate(n,(x,298),xytext=(0,-23),textcoords='offset points',ha='center',fontsize=8)
a.set_xlabel('B atomic fraction (compound positions labelled below)',labelpad=24);save(fig,'ann6')
