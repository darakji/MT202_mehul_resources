import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from pathlib import Path
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Serif','axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':11,'figure.dpi':130,'pdf.fonttype':42})
D=Path(__file__).parent; blue='#204c60'; red='#a65a3c'; grey='#65747b'; green='#388064'
def save(fig,n): fig.tight_layout(pad=1.1); fig.savefig(D/(n+'.pdf'),bbox_inches='tight'); plt.close(fig)
def axg(a): a.set(xlim=(0,1),xlabel='$x_B$',ylabel='$g$ (schematic)',xticks=[0,.5,1],yticks=[])
def hull(x,y):
 h=[]
 for i in range(len(x)):
  while len(h)>1 and (y[h[-1]]-y[h[-2]])*(x[i]-x[h[-1]])>(y[i]-y[h[-1]])*(x[h[-1]]-x[h[-2]])+1e-13: h.pop()
  h.append(i)
 return h
x=np.linspace(0,1,501)
fig,axs=plt.subplots(1,2,figsize=(7.0,2.7))
g=18*(x-.2)**2*(x-.8)**2
axs[0].plot(x,g,color=blue); axs[0].plot([.2,.8],[0,0],'--',color=red); axs[0].set_title('One structural branch'); axs[0].text(.5,.21,'miscibility gap',ha='center',fontsize=9)
for a in axs: axg(a)
g1=3*(x-.2)**2; g2=3*(x-.8)**2
axs[1].plot(x,g1,color=blue,label=r'$\alpha$'); axs[1].plot(x,g2,color=green,label=r'$\beta$'); axs[1].plot([.2,.8],[0,0],'--',color=red); axs[1].set_title('Two structural branches'); axs[1].legend(frameon=False); save(fig,'structure-competition')
fig,a=plt.subplots(figsize=(5,2.8)); pts=np.array([[.1,.7],[.45,.56],[.85,.05]])
a.plot(*pts.T,'o--',color=grey); a.plot(*pts[[0,2]].T,'o-',color=blue); a.annotate('remove $j$',pts[1],(.52,.79),arrowprops={'arrowstyle':'->'},fontsize=10); a.text(.14,.7,'$i$'); a.text(.85,.1,'$k$'); axg(a); a.set_ylim(-.05,.9); save(fig,'slope-removal')
def plot_hull(xs,ys,labels,name,offsets):
 h=hull(xs,ys); fig,a=plt.subplots(figsize=(6.3,3.5)); a.plot(np.array(xs)[h],np.array(ys)[h],'-',color=blue,lw=1.8); a.axhline(0,color=grey,lw=.7,ls=':');
 for i,(xx,yy,l) in enumerate(zip(xs,ys,labels)):
  a.plot(xx,yy,'o',mec=blue,mfc=blue if i in h else 'white',ms=5); a.annotate(l,(xx,yy),xytext=offsets[i],textcoords='offset points',ha='center',fontsize=9)
 a.set(xlabel='Atomic fraction of '+('Y' if name=='hw11-hull' else 'O'),ylabel='Formation energy (eV/atom)',xlim=(-.05,1.05)); a.margins(y=.22); save(fig,name)
plot_hull([0,.2,.25,1/3,.5,2/3,.75,.8,1],[0,-.36,-.625,-2.6/3,-1.5,-2.2/3,-.5,-.375,0],['X','$X_4Y$','$X_3Y$','$X_2Y$','XY','$XY_2$','$XY_3$','$XY_4$','Y'],'hw11-hull',[(0,9),(-5,8),(0,9),(0,9),(0,-15),(8,9),(-12,10),(11,10),(0,9)])
plot_hull([0,.3,.5,.6,.625,2/3,5/7,10/13,1],[0,-.5,-2.3,-2.5,-2.2,-2.5,-2.3,-1.4,0],['V','$V_7O_3$','VO','$V_2O_3$','$V_3O_5$','$VO_2$','$V_2O_5$','$V_3O_{10}$','O'],'vo-hull',[(0,9),(0,9),(-15,-12),(-17,-17),(0,10),(10,-17),(22,4),(14,5),(0,9)])
fig,axs=plt.subplots(1,2,figsize=(7,2.8))
for a,offset,t in zip(axs,[0,-.8],['Low temperature','Higher temperature']):
 g=3*(x-.5)**2+offset; y=np.minimum(g,np.where(np.isclose(x,.5),-.55,np.inf)); h=hull(x,y); a.plot(x,g,color=blue,label='solution'); a.plot(.5,-.55,'o',color=red,label='compound'); a.plot(x[h],y[h],color=green,ls='--',lw=1.3,label='hull'); axg(a); a.set_title(t); a.set_ylim(-.9,.85)
axs[1].legend(frameon=False,fontsize=8);save(fig,'compound-temperature')
fig,axs=plt.subplots(1,3,figsize=(8.3,2.65));
for a,off,t in zip(axs,[.19,0,-.16],['$T<T_E$','$T=T_E$','$T>T_E$']):
 ga=5*(x-.15)**2; gb=5*(x-.85)**2; gl=4*(x-.5)**2+off; g=np.minimum.reduce([ga,gb,gl]); h=hull(x,g)
 for z,c,l in [(ga,blue,r'$\alpha$'),(gl,red,'L'),(gb,green,r'$\beta$')]: a.plot(x,z,color=c,lw=1,label=l)
 a.plot(x[h],g[h],'k--',lw=1.1); axg(a); a.set_ylim(-.24,.9); a.set_title(t)
axs[0].legend(frameon=False,fontsize=8,loc='upper center',ncol=3);save(fig,'eutectic-construction')
def pd(a): a.set(xlim=(0,1),ylim=(0,1),xlabel='$x_B$',ylabel='$T$',xticks=[0,.5,1],yticks=[])
def lines(a,seqs):
 for s in seqs: a.plot(*np.array(s).T,color=blue,lw=1.4)
def labels(a,seq):
 for xx,yy,t in seq: a.text(xx,yy,t,ha='center',va='center',fontsize=9)
fig,axs=plt.subplots(1,2,figsize=(7.2,3.3)); a,b=axs
for q in axs: pd(q)
lines(a,[[(0,.9),(.45,.46),(1,.83)],[(0,.9),(.15,.46)],[(1,.83),(.83,.46)],[(.15,.46),(.83,.46)],[(.15,.46),(.04,0)],[(.83,.46),(.94,0)]])
labels(a,[(.48,.82,'L'),(.23,.56,r'$\alpha+L$'),(.7,.55,r'$L+\beta$'),(.07,.35,r'$\alpha$'),(.94,.35,r'$\beta$'),(.5,.24,r'$\alpha+\beta$'),(.49,.44,'')]); a.set_title('(a) Eutectic'); a.text(.46,.46,'E',ha='center',va='bottom',fontsize=9)
lines(b,[[(0,.94),(.8,.56),(1,.38)],[(0,.94),(.2,.56)],[(.2,.56),(.8,.56)],[(.2,.56),(.1,0)],[(.52,.56),(.39,0)],[(.52,.56),(.74,.38),(1,.38)],[(.74,.38),(.86,0)],[(1,.38),(1,0)]])
# local peritectic only; remove misleading extra low-temperature topology, use cropped schematic with boundaries continuing off frame
b.clear(); pd(b); lines(b,[[(.02,.95),(.8,.5),(.98,.28)],[(.02,.95),(.2,.5),(.12,.03)],[(.2,.5),(.8,.5)],[(.52,.5),(.42,.03)],[(.52,.5),(.67,.03)]])
labels(b,[(.74,.84,'L'),(.31,.65,r'$\alpha+L$'),(.07,.39,r'$\alpha$'),(.28,.24,r'$\alpha+\beta$'),(.54,.24,r'$\beta$'),(.79,.2,r'$\beta+L$')]); b.set_xticks([0,.5,1]);b.set_xticklabels(['0','','']);b.set_xlabel('$x_B$ (local interval)');b.set_title('(b) Peritectic (local)');save(fig,'invariant-blocks')
fig,axs=plt.subplots(1,2,figsize=(7.2,3.1)); a,b=axs
for q in axs: pd(q)
lines(a,[[(0,.82),(.22,.4)],[(.77,.43),(1,.94)],[(0,.4),(.5,.4)],[(.5,.43),(1,.43)],[(.5,0),(.5,.86)]])
for xe,te in [(.22,.4),(.77,.43)]:
 xx=np.linspace(min(xe,.5),max(xe,.5),120);a.plot(xx,.86-(.86-te)*((xx-.5)/(xe-.5))**2,color=blue,lw=1.4)
labels(a,[(.5,.96,'L'),(.1,.48,'A+L'),(.38,.53,r'$\gamma+L$'),(.63,.53,r'$\gamma+L$'),(.9,.54,'B+L'),(.22,.18,r'$A+\gamma$'),(.78,.18,r'$\gamma+B$')]); a.set_title('Congruent melting')
lines(b,[[(0,.48),(.22,.74),(.38,.95)],[(0,.48),(.13,.25),(.20,0)],[(.38,.95),(.68,.74),(.88,.4)]])
# show local polymorph only, no extra unrelated line
b.clear(); pd(b); lines(b,[[(0,.48),(.18,.65),(.37,1)],[(0,.48),(.14,.27),(.22,0)]])
labels(b,[(.07,.12,r'$\alpha$'),(.1,.82,r'$\beta$'),(.26,.48,r'$\alpha+\beta$'),(.75,.18,r'$\alpha$')]); # correct alpha beta orientation for lines spreading with x: above upper beta, below lower alpha, between alpha+beta
b.clear();pd(b);lines(b,[[(0,.48),(.35,.70),(1,.9)],[(0,.48),(.35,.29),(1,.15)]])
labels(b,[(.43,.86,r'$\beta$'),(.5,.1,r'$\alpha$'),(.55,.49,r'$\alpha+\beta$')]);b.set_xticks([0,.5,1]);b.set_xticklabels(['0','','']);b.set_xlabel('$x_B$ (A-rich interval)');b.set_title('Local polymorphic transition');save(fig,'congruent')
fig,axs=plt.subplots(1,2,figsize=(7.2,2.8))
for a,order,title in zip(axs,[[r'$\alpha$','L',r'$\beta$'],[r'$\alpha$',r'$\beta$','L']],['Eutectic','Peritectic']):
 for c,lab,col in zip([.2,.5,.8],order,[blue,red,green]):
  z=5*(x-c)**2+.15*x; a.plot(x,z,color=col,label=lab); a.plot(c-.015,.15*(c-.015),'o',color=col,ms=3) if False else None
 a.plot(x,.15*x,'--',color='black'); axg(a); a.set_ylim(-.03,.8); a.set_title(title); a.legend(frameon=False,fontsize=8,ncol=3)
save(fig,'triple-tangents')
# HW11 Q3: plot exact topology with numbered solid fields in narrow regions; labels in caption/strip
fig,a=plt.subplots(figsize=(8.2,5.0)); q=[0,2/3,3/4,7/9,5/6,1]; tm=[840,850,1012,1100,1185,1452];
liqx=[0,.15,.4,.62,.72,5/6,.92,1]; liqt=[840,623,850,1012,1100,1185,1050,1452];
a.plot(liqx,liqt,color=blue,lw=1.7)
for xx,tt in zip(q,tm): a.plot([xx,xx],[390,tt],color=blue,lw=1.2)
for x0,x1,t in [(0,2/3,623),(.4,3/4,850),(.62,7/9,1012),(.72,5/6,1100),(5/6,1,1050)]:a.plot([x0,x1],[t,t],color=blue,lw=1.2)
for xx,tt,lab,dx,dy in [(0,840,'840',12,8),(.15,623,'623',0,-17),(.4,850,'850*',-5,10),(.62,1012,'1012',-11,9),(.72,1100,'1100*',-15,8),(5/6,1185,'1185',-10,10),(.92,1050,'1050*',8,-18),(1,1452,'1452',-20,0)]:
 a.plot(xx,tt,'o',color=red,ms=3.5);a.annotate(lab,(xx,tt),xytext=(dx,dy),textcoords='offset points',ha='center',fontsize=9)
labels(a,[(.42,1260,'L'),(.055,660,'A+L'),(.49,710,'$AB_2+L$'),(.68,925,'$AB_3+L$'),(.735,1050,'') ,(.78,1135,'$AB_5+L$'),(.975,1180,'B+L'),(.895,1069,'$AB_5+L$'),(.32,490,'A+$AB_2$'),(.91,490,'$AB_5$+B')]);
a.annotate('$A_2B_7+L$',(.74,1060),(.47,1150),arrowprops={'arrowstyle':'->','lw':.7},fontsize=9)
for i,(l,r) in enumerate(zip(q[1:4],q[2:5]),1): a.text((l+r)/2,470,str(i),ha='center',fontsize=9)
a.set(xlim=(-.025,1.025),ylim=(390,1510),ylabel='Temperature (°C)',xlabel='Atomic fraction B',xticks=[0,.15,.4,.62,2/3,.75,7/9,5/6,.92,1]); a.set_xticklabels(['A','0.15','0.40','0.62','$AB_2$','$AB_3$','$A_2B_7$','$AB_5$','0.92','B'],rotation=50,ha='right',fontsize=8)
a.text(.02,.97,'* assumed temperature',transform=a.transAxes,fontsize=9,va='top'); fig.text(.5,.012,'1: $AB_2+AB_3$    2: $AB_3+A_2B_7$    3: $A_2B_7+AB_5$',ha='center',fontsize=9);fig.tight_layout(rect=[0,.045,1,1]);fig.savefig(D/'hw11-construction.pdf',bbox_inches='tight');plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(7.2,2.8));ga=3*(x-.17)**2;gb=3*(x-.83)**2
for a,on in zip(axs,[True,False]):
 y=np.minimum(ga,gb);a.plot(x,ga,color=blue);a.plot(x,gb,color=green)
 if on:y[250]=-.16;a.plot(.5,-.16,'o',color=red)
 else:a.plot(.5,-.16,'x',color=red)
 h=hull(x,y);a.plot(x[h],y[h],'k--',lw=1.3);axg(a);a.set_ylim(-.25,.65);a.set_title('All phases allowed' if on else r'$\gamma$ suppressed')
save(fig,'suppressed')
fig,a=plt.subplots(figsize=(6.5,3.9));
# Use approximate knots with monotone smooth interpolation where appropriate
from scipy.interpolate import PchipInterpolator
def smooth(xs,ys):
 xx=np.linspace(xs[0],xs[-1],150);a.plot(xx,PchipInterpolator(xs,ys)(xx),color=blue,lw=1.4)
smooth([0,.3,.65,.887],[660.452,550,450,381]);smooth([0,.2,.45,.67],[660.452,505,455,381]);smooth([.887,1],[381,419.58]);smooth([.972,1],[381,419.58]);smooth([.67,.59],[381,277]) if False else smooth([.59,.67],[277,381]);smooth([.165,.38,.59],[277,351.5,277]);smooth([0,.06,.165],[0,230,277]);smooth([.972,.984,1],[381,277,0]);a.hlines([381,277],[.67,.165],[.972,.984],color=blue,lw=1.2);a.axvline(.5,ls='--',color=grey,lw=.9);labels(a,[(.48,585,'L'),(.36,500,'FCC+L'),(.22,380,'FCC'),(.37,310,'FCC$_1$+FCC$_2$'),(.74,320,'FCC$_2$+Zn'),(.53,155,'FCC$_1$+Zn')]);a.annotate('Zn-rich solid',xy=(.994,180),xytext=(.70,105),arrowprops={'arrowstyle':'->','lw':.7},fontsize=8);a.text(.39,360,'351.5',fontsize=8);a.text(.80,392,'381',fontsize=8);a.text(.78,258,'277',fontsize=8);a.set(xlim=(0,1.02),ylim=(0,720),xlabel='Atomic fraction Zn',ylabel='Temperature (°C)');save(fig,'alzn')
fig,axs=plt.subplots(1,2,figsize=(7.2,3.2)); a,b=axs
p1,p2=70,25; bub=(1-x)*p1+x*p2;dew=1/((1-x)/p1+x/p2);a.plot(x,bub,color=blue);a.plot(x,dew,color=green);a.fill_between(x,dew,bub,color=blue,alpha=.1);p=42;xl=(p1-p)/(p1-p2);yg=xl*p2/p;a.plot([yg,xl],[p,p],'k--',lw=1);labels(a,[(.63,60,'liquid'),(.74,34.5,'L+G'),(.35,17,'gas')]);a.set(xlabel='$x_B$ or $y_B$',ylabel='Pressure (kPa)',ylim=(0,80),xlim=(0,1));a.set_title('Ideal solution')
# immiscible liquid limit p-dew branches
ye=p2/(p1+p2);b.plot(x[x<=ye],p1/(1-x[x<=ye]),color=blue);b.plot(x[x>=ye],p2/x[x>=ye],color=blue);b.hlines(p1+p2,0,1,color=blue);b.plot(ye,p1+p2,'o',color=red);labels(b,[(.5,108,'$L_A+L_B$'),(.11,89,'$L_A+G$'),(.73,70,'$G+L_B$'),(.45,17,'G')]);b.set(xlim=(0,1),ylim=(0,120),xlabel='Overall fraction B',ylabel='Pressure (kPa)');b.set_title('Immiscible-liquid limit');save(fig,'pressure-composition')
fig,axs=plt.subplots(1,2,figsize=(6.7,2.65));
for a,dist,title in zip(axs,[False,True],['Host lattice','Large substitutional solute']):
 for i in range(5):
  for j in range(3):
   u=np.array([i,j],float);d=u-[2,1];r=np.linalg.norm(d);u=u+(0.15*d/r if dist and 0<r<1.5 else 0);a.add_patch(Circle(u,.36 if not (dist and r==0) else .57,facecolor=red if dist and r==0 else '#c2d1d7',edgecolor=blue,lw=.8))
 a.set(xlim=(-.55,4.55),ylim=(-.55,2.55),aspect='equal',title=title);a.axis('off')
save(fig,'size-mismatch')
fig,axs=plt.subplots(1,2,figsize=(6.8,2.9));E=np.linspace(-3,3,250)
for a,shift,title in zip(axs,[.3,2.0],['Similar energies','Different energies']):
 a.plot(np.exp(-((E+.2)/.65)**2),E,color=blue,label='A');a.plot(.85*np.exp(-((E-shift+.2)/.65)**2),E,color=red,label='B');a.set(xlabel='DOS (arbitrary)',ylabel='Energy',xticks=[],yticks=[],title=title);a.legend(frameon=False)
save(fig,'dos-qualitative')
fig,a=plt.subplots(figsize=(6.3,2.4));
for j in range(3):
 for i in range(10): a.add_patch(Circle((i,j),.38,facecolor='#bdcdd4',edgecolor=blue,lw=.7))
for j in range(3,6):
 for i in range(10): a.add_patch(Circle((i,j),.32,facecolor='#e3c4a9',edgecolor=red,lw=.7))
a.annotate('',(1,5.65),(2,5.65),arrowprops={'arrowstyle':'<->','color':blue});a.text(1.5,5.75,"$a'$",ha='center');a.text(10.1,4,'film',va='center');a.text(10.1,1,'substrate',va='center');a.set(xlim=(-.6,12),ylim=(-.5,6.2),aspect='equal');a.axis('off');save(fig,'epitaxy')
fig,a=plt.subplots(figsize=(5.4,2.7));u=np.linspace(.05,8,300);s=u/np.expm1(u)-np.log(-np.expm1(-u));a.plot(u,s,color=blue);a.set(xlabel=r'$\hbar\omega/(k_BT)$',ylabel=r'$s_{\mathrm{vib}}/k_B$');save(fig,'vib-entropy')
