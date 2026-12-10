import numpy as np
from scipy.optimize import brentq
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=8.314; pa=101325
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':140,'savefig.bbox':'tight','axes.labelsize':10})
blue='#204c60'; red='#ac6345'; green='#307c6c'
def save(fig,name): fig.savefig('figures/'+name+'.pdf'); plt.close(fig)
# original data are explicitly normalized per common amount of atoms (wording f.u. ambiguous)
base=[('X',0,0),('X6Y',1/7,-1),('X4Y',1/5,-1.5),('X3Y a',1/4,-2.7),('X3Y b',1/4,-3),('X2Y',1/3,-3.5),('X4Y3',3/7,-4),('XY g',.5,-4.4),('XY d',.5,-5),('XY e',.5,-4.8),('X3Y4',4/7,-4),('X2Y3',.6,-4.2),('XY2',2/3,-3),('XY3',.75,-2),('Y',1,0)]
d24=[(n,x,{'X2Y':-3.41,'X4Y3':-3.9,'XY d':-4.2,'XY e':-3.6}.get(n,e)) for n,x,e in base]+[('X3Y theta',.25,-2.94)]
d25=[('X',0,0),('X6Y',1/7,-1.85),('X4Y',.2,-2.2),('X3Y 1',.25,-2.6),('X3Y 2',.25,-3),('X2Y',1/3,-2.7),('X3Y2 1',.4,-3.2),('X3Y2 2',.4,-3.6),('X4Y3',3/7,-3.95),('XY 1',.5,-3.6),('XY 2',.5,-3),('XY 3',.5,-4),('X3Y4',4/7,-3.9),('X2Y3 1',.6,-4.1),('X2Y3 2',.6,-4.3),('XY2',2/3,-3),('XY3 1',.75,-2.8),('XY3 2',.75,-3.1),('XY4',.8,-2.4),('XY6',6/7,-1.45),('Y',1,0)]
for year,data in [(2023,base),(2024,d24),(2025,d25)]:
 best={}
 for p in data:
  if p[1] not in best or p[2]<best[p[1]][2]: best[p[1]]=p
 pts=sorted(best.values(),key=lambda p:p[1]); h=[]
 def slope(a,b):return (b[2]-a[2])/(b[1]-a[1])
 for p in pts:
  while len(h)>=2 and slope(h[-2],h[-1])>=slope(h[-1],p)-1e-10: h.pop()
  h.append(p)
 supports=[]
 for a,b in zip(pts,pts[1:]): pass
 for i,a in enumerate(pts):
  for b in pts[i+1:]:
   m=slope(a,b); c=a[2]-m*a[1]
   if all(p[2]>=m*p[1]+c-1e-9 for p in data): supports.append((a[0],b[0]))
 print(year,'hull',h,'supports',supports)
 for a,b in zip(h,h[1:]):
  m=slope(a,b); c=a[2]-m*a[1]; print(a[0],b[0], 'slope',m,'intercepts',c,c+m)
 # label by table row, not text crowded at coincident x
 fig,ax=plt.subplots(figsize=(6.6,3.0)); ax.plot([p[1] for p in h],[p[2] for p in h],color=green,lw=1.8,label='lower envelope')
 for i,p in enumerate(data,1):
  ax.scatter(p[1],p[2],s=24,c=green if p in h else red,marker='o' if p in h else 'x',zorder=3)
  # separate near-coincident polymorph labels with short leaders
  same=sorted([q for q in data if abs(q[1]-p[1])<1e-10],key=lambda q:q[2]); rank=same.index(p);
  if len(same)>1:
   off=((-13,-10) if rank==0 else (15,5+11*(rank-1)))
   ax.annotate(str(i),(p[1],p[2]),xytext=off,textcoords='offset points',ha='center',fontsize=8,arrowprops=dict(arrowstyle='-',color='#777777',lw=.45))
  elif p in h: ax.annotate(str(i),(p[1],p[2]),xytext=(0,-12),textcoords='offset points',ha='center',fontsize=8)
  else: ax.annotate(str(i),(p[1],p[2]),xytext=(5,5),textcoords='offset points',fontsize=8)
 ax.set(xlabel='Atomic fraction of Y',ylabel='Formation energy (common basis)',xlim=(-.04,1.04),ylim=(min(p[2] for p in data)-.55,.45)); ax.legend(loc='upper center',frameon=False); save(fig,f'hull{year}')
 with open(f'figures/hull{year}_data.tex','w') as f:
  f.write(r'\begin{center}\small\begin{tabular}{r l r r l}\toprule No. & Phase & $x_Y$ & $e$ & Status\\\midrule'+'\n')
  for i,(n,x,e) in enumerate(data,1):f.write(f'{i} & {n} & {x:.5f} & {e:.2f} & '+('vertex' if (n,x,e) in h else 'above')+r'\\'+'\n')
  f.write(r'\bottomrule\end{tabular}\end{center}')
# dew
ps=lambda t:np.exp(-40600/R*(1/(np.asarray(t)+273)-1/373))
p0=.54*ps(32); dew=brentq(lambda t:ps(t)-p0,0,32); dew_density=brentq(lambda t:ps(t)-p0*(t+273)/305,0,32)
print('2023 dew',p0,dew,dew_density,'time',19+(22-dew),19+(22-dew_density))
palt=.257-10.7*2400/pa; ice=.005*np.exp(-54153/R*(1/267-1/273)); print('2024 snow',palt,ice,palt/ice,'fractional',.257*(1-10.7*2400/pa))
# 2025 pitch absolute humidity assumed vapor pressure equivalent or actual density
high={-5:30,-4:28,-3:32,-2:26,-1:30,0:29}; low={-5:18,-4:17,-3:14,-2:18,-1:13,0:18}
def T(d,t): return low[d]+(high[d]-low[d])*(t-6)/8 if t<=14 else high[d]+(low[d+1]-high[d])*(t-14)/16
def humid(d,t,density=False):
 def cap(day):return ps(high[day])/(high[day]+273) if density else ps(high[day])
 mn=.2*cap(d-1); mx=.8*cap(d); prev=.8*cap(d-1); nextmn=.2*cap(d)
 h=mn+(prev-mn)*(8-t)/16 if t<=8 else mn+(mx-mn)*(t-8)/8 if t<=16 else mx+(nextmn-mx)*(t-16)/16
 return h*(T(d,t)+273) if density else h
fig,axs=plt.subplots(2,2,figsize=(7,4.9),sharex=True)
for d,ax in zip(range(-4,0),axs.ravel()):
 tt=np.linspace(6,17,1101)
 for dens in [False,True]:
  f=lambda t:humid(d,t,dens)-ps(T(d,t)); knots=[6,8,14,16,17]; roots=[]
  for a,b in zip(knots,knots[1:]):
   # scan each segment to capture all roots
   q=np.linspace(a,b,51)
   for u,v in zip(q,q[1:]):
    if f(u)*f(v)<0:roots.append(brentq(f,u,v))
  bounds=[6]+roots+[17]; intervals=[(a,b) for a,b in zip(bounds,bounds[1:]) if f((a+b)/2)>0]; print('pitch',d,dens,intervals,'hours',sum(b-a for a,b in intervals),'max RH',max(humid(d,t,dens)/ps(T(d,t)) for t in tt))
  ax.plot(tt,[humid(d,t,dens)/ps(T(d,t)) for t in tt],color=red if dens else blue,ls='--' if dens else '-',label='density' if dens else 'pressure proxy')
 ax.axhline(1,color='black',lw=.8);ax.set_title(f'Day {d}');ax.set_ylabel('RH (fraction)');ax.set_xticks([6,8,12,14,16,17]);ax.set_ylim(0,1.6)
axs[-1,0].set_xlabel('Hour');axs[-1,1].set_xlabel('Hour');axs[0,0].legend(fontsize=7,frameon=False);fig.tight_layout();save(fig,'pitch25')
# ideal solid-liquid at 700K
A=np.exp(34918.8/R*(1/700-1/600)); B=np.exp(46558.4/R*(1/700-1/800)); xL=(1-B)/(A-B);print('2023 ideal xA L,S',xL,A*xL,'ratios',A,B)
print('Ni transition',55000/(55000/630-R*np.log(.99)))
# ideal solid two phase example, symmetrical differences delta A beta-alpha = delta B alpha-beta = D
Tvals=np.linspace(250,1500,200); x=1/(1+np.exp(6000/(R*Tvals)));fig,ax=plt.subplots(figsize=(5,2.6));ax.plot(x,Tvals,c=blue);ax.plot(1-x,Tvals,c=blue);ax.text(.03,950,r'$\alpha$');ax.text(.5,850,r'$\alpha+\beta$',ha='center');ax.text(.94,950,r'$\beta$',ha='right');ax.set(xlabel='$x_B$',ylabel='T (K)',xlim=(0,1),ylim=(250,1500));save(fig,'ideal_solids24')
# 2023 pressure diagram normalized pressure increment / RT/dv
xx=np.linspace(0,.23,120);fig,ax=plt.subplots(figsize=(5,2.5));ax.plot(xx,-np.log(1-xx),c=blue);ax.plot([0,0],[0,.26],c=blue);ax.hlines(-np.log(.9),0,.1,color=green,linestyle='--');ax.plot(.1,-np.log(.9),'o',c=green);ax.text(.025,.18,'BCC + FCC');ax.text(.18,.08,'FCC');ax.set(xlabel='$x_B$',ylabel=r'$(p-p_0)\Delta v/(RT)$',xlim=(-.01,.23),ylim=(0,.26));save(fig,'pressure23')
# glass, illustrative constant positive expansion exactly exponential
fig,ax=plt.subplots(figsize=(5.5,2.8));Tg=600;Tm=1000; t=np.linspace(300,1400,200);vliq=lambda t:1.1*np.exp(0.00020*(t-Tm));vsol=lambda t:1.0*np.exp(.00007*(t-Tm));vglass=lambda t:vliq(Tg)*np.exp(.00008*(t-Tg));ax.plot(t[t>=Tm],vliq(t[t>=Tm]),c=blue,label='liquid');ax.plot(t[t<=Tm],vsol(t[t<=Tm]),c=green,label='crystal');ax.plot([Tm,Tm],[vsol(Tm),vliq(Tm)],c=green);u=np.linspace(Tg,Tm,80);ax.plot(u,vliq(u),'--',c=red,label='supercooled liquid');u=np.linspace(300,Tg,80);ax.plot(u,vglass(u),c=red,label='glass');ax.axvline(Tg,c='gray',ls=':',lw=.8);ax.axvline(Tm,c='gray',ls=':',lw=.8);ax.set(xlabel='Temperature (schematic K)',ylabel='Relative molar volume');ax.annotate('$T_g$',(Tg,1.0),xytext=(-9,-25),textcoords='offset points',fontsize=8);ax.annotate('$T_m$',(Tm,1.0),xytext=(-9,-25),textcoords='offset points',fontsize=8);ax.legend(fontsize=7,frameon=False,ncol=2);save(fig,'glass24')
# 2023 F2 topology from explicit invariant table: all inferred liquid compositions are marked as illustrative.
fig,ax=plt.subplots(figsize=(7.3,4.3));
# liquidus segments, all meet at invariant endpoints
for x,y in [([0,.145,.175],[1500,1350,1200]),([.175,.205,.333333],[1200,1250,1700]),([1/3,.415,.5,.74,.82,1],[1700,1550,1650,1400,1300,2300])]:ax.plot(x,y,c=blue,lw=1.6)
# invariant horizontals
for y,a,b in [(1350,0,.145),(1250,.205,1/3),(1200,.125,2/9),(1550,1/3,.485),(1400,.53,.74),(1300,2/3,.90),(1190,2/3,1)]:ax.hlines(y,a,b,color=blue,lw=1.25)
# line compounds
for x,y in [(.125,1350),(2/9,1250),(1/3,1700),(2/3,1400)]:ax.vlines(x,1000,y,color=green,lw=1.5)
# AB finite range, solidus and solvus continuous. at 1550 left .485, right .515 along right branch
ax.plot([.47,.48,.485,.5],[1000,1400,1550,1650],c=green,lw=1.4)
ax.plot([.53,.53,.53,.5],[1000,1200,1400,1650],c=green,lw=1.4)
# terminal gamma boundaries
ax.plot([.95,.90,1],[1190,1300,2300],c=green,lw=1.4);ax.plot([.95,1],[1190,1750],c=green,lw=1.4)
for x,y,txt in [(0.045,1405,r'$\alpha+L$'),(.15,1280,'A7B+L'),(.27,1450,'A2B+L'),(.42,1605,'L'),(.60,1470,'AB+L'),(.72,1320,'AB2+L'),(.93,1800,r'$\gamma+L$'),(.966,1450,r'$\gamma$'),(.985,1270,r'$\beta+\gamma$'),(.81,1230,r'AB2+$\gamma$'),(.85,1080,r'AB2+$\beta$'),(.27,1100,'A7B2+A2B'),(.41,1360,'A2B+AB'),(.60,1100,'AB+AB2'),(.06,1100,r'$\alpha$+A7B'),(.174,1080,'A7B+A7B2'),(.72,1920,'L')]:ax.text(x,y,txt,ha='center',fontsize=7)
ax.text(.5,1230,'AB',rotation=90,ha='center',va='center',fontsize=8)
ax.set(xlabel='$x_B$',ylabel='Temperature (K)',xlim=(0,1),ylim=(1000,2400),xticks=[0,.125,2/9,1/3,.5,2/3,.9,1]);ax.set_xticklabels(['A','1/8','2/9','1/3','1/2','2/3','0.90','B']);ax.set_yticks([1190,1300,1400,1500,1550,1650,1700,1750,2300]);
# closely spaced invariant labels are listed separately rather than overlapping axis ticks
for x,y,lab,off in [(.145,1350,'1350',(5,11)),(.205,1250,'1250',(12,11)),(.175,1200,'1200',(-5,-15))]:
 ax.scatter([x],[y],s=10,c=blue,zorder=5);ax.annotate(lab,(x,y),xytext=off,textcoords='offset points',fontsize=7,color=blue,arrowprops=dict(arrowstyle='-',lw=.5,color=blue))
save(fig,'complex23')
# 2025 feldspar: illustrative tie points at 1100 from strictly convex piecewise quadratic models.
c=.4; K=2000.; d=100.; bl=200/c**2; br=300/(1-c)**2
xs=[]; xl=[]
for sign,b in [(-1,bl),(1,br)]:
 xs.append(c+sign*np.sqrt(d*(K+b)/(K*b)));xl.append(c+sign*np.sqrt(d*K/(b*(K+b))))
print('feldspar 1100 illustrative tie points',xs,xl)
fig,ax=plt.subplots(figsize=(6.5,3.6));
# use interpolated T-x curves with selected points and exact reported extrema
for a,b,tm in [(xs[0],xl[0],1200),(xs[1],xl[1],1300)]:
 end=0 if a<c else 1
 ax.plot([end,b,c],[tm,1100,1000],c=blue,lw=1.8);ax.plot([end,a,c],[tm,1100,1000],c=green,lw=1.8)
 ax.hlines(1100,min(a,b),max(a,b),colors='gray',linestyles='--')
# dome param sqrt from 298 K to 800C: choose values at 700 by same model
T=np.linspace(25,800,300);z=np.sqrt((800-T)/775); a=c-.3*z; b=c+.35*z;ax.plot(a,T,c=red);ax.plot(b,T,c=red)
ax.hlines(700,a[np.argmin(abs(T-700))],b[np.argmin(abs(T-700))],color='gray',ls='--');ax.plot(c,800,'o',c=red)
ax.text(.4,1260,'Liquid',ha='center');ax.text(.2,900,'Solid');ax.text(.41,350,r'$s_1+s_2$',ha='center');ax.annotate('s+L',(.115,1100),xytext=(.16,1190),arrowprops=dict(arrowstyle='->',lw=.7),ha='center',fontsize=8);ax.annotate('s+L',(.752,1100),xytext=(.82,1230),arrowprops=dict(arrowstyle='->',lw=.7),ha='center',fontsize=8);ax.set(xlim=(0,1),ylim=(25,1400),xlabel='$x_K$',ylabel='Temperature (°C)');save(fig,'feldspar25')
fig,axs=plt.subplots(1,3,figsize=(7.2,2.5));x=np.linspace(0,1,700)
a=c-.3*np.sqrt(100/775);b=c+.35*np.sqrt(100/775);g=np.where(x<a,20*(x-a)**2,np.where(x>b,20*(x-b)**2,9000*(x-a)**2*(x-b)**2));axs[0].plot(x,g,c=green);axs[0].hlines(0,a,b,colors=blue);axs[0].scatter([a,b],[0,0],s=12,c=blue);axs[0].set_title('700 °C');axs[0].annotate('$x_1$',(a,0),xytext=(-8,7),textcoords='offset points',fontsize=8);axs[0].annotate('$x_2$',(b,0),xytext=(3,7),textcoords='offset points',fontsize=8)
for ax,T in zip(axs[1:],[1100,1000]):
 gs=K*(x-c)**2;gl=gs+np.where(x<c,bl,br)*(x-c)**2-(T-1000);ax.plot(x,gs,c=green,label='solid');ax.plot(x,gl,c=blue,label='liquid')
 if T==1100:
  for a,b in zip(xs,xl):
   m=2*K*(a-c);line=K*(a-c)**2+m*(np.array([a,b])-a);ax.plot([a,b],line,c=red,lw=2);ax.scatter([a,b],line,s=13,c=red)
 else:ax.scatter(c,0,c=red,s=15);ax.hlines(0,.23,.57,colors=red,lw=1)
 ax.set_title(f'{T} °C');ax.legend(fontsize=7,frameon=False)
for ax in axs:ax.set_xlabel('$x_K$');ax.set_yticks([]);ax.set_ylabel('g (arb.)');ax.set_xlim(0,1)
fig.tight_layout();save(fig,'feldspar_g25')
# alternative monotonic lens example
fig,ax=plt.subplots(figsize=(4.7,2.4));x=np.linspace(0,1,150);baseT=1200+100*x;ax.plot(x,baseT+75*x*(1-x),c=blue);ax.plot(x,baseT-75*x*(1-x),c=green);ax.text(.5,1300,'L');ax.text(.5,1249,'s+L',ha='center');ax.text(.5,1198,'s');ax.set(xlabel='$x_K$',ylabel='Temperature (°C)',ylim=(1170,1335),xlim=(0,1));save(fig,'feldspar_alt25')
# van der Waals cycle numerical states, consistent stable branch
fig,axs=plt.subplots(1,2,figsize=(6.6,2.6));B=.2;A=.2;cv=1.5;TH=3;TL=2;vA=1.;vB=1.8;r=(TH/TL)**cv;vC=B+(vB-B)*r;vD=B+(vA-B)*r
for (a,b,fn) in [(vA,vB,lambda v:TH+0*v),(vB,vC,lambda v:TH*((vB-B)/(v-B))**(1/cv)),(vC,vD,lambda v:TL+0*v),(vD,vA,lambda v:TL*((vD-B)/(v-B))**(1/cv))]:
 v=np.linspace(a,b,100);p=fn(v)/(v-B)-A/v**2;axs[0].plot(v,p,c=blue);i=50;axs[0].annotate('',xy=(v[i+5],p[i+5]),xytext=(v[i-5],p[i-5]),arrowprops=dict(arrowstyle='->',color=blue))
for n,v,t in zip('ABCD',[vA,vB,vC,vD],[TH,TH,TL,TL]):axs[0].annotate(n,(v,t/(v-B)-A/v**2),xytext=(4,5),textcoords='offset points')
axs[0].set(xlabel='V (scaled)',ylabel='p (scaled)');ss=np.log((vB-B)/(vA-B));axs[1].plot([0,ss,ss,0,0],[TH,TH,TL,TL,TH],c=blue);
for a,b in [((0,TH),(ss,TH)),((ss,TH),(ss,TL)),((ss,TL),(0,TL)),((0,TL),(0,TH))]:
 a=np.array(a);b=np.array(b);axs[1].annotate('',xy=a+.59*(b-a),xytext=a+.41*(b-a),arrowprops=dict(arrowstyle='->',color=blue,lw=1));
axs[1].set(xlabel='S - S_A (scaled)',ylabel='T (scaled)',xlim=(-.1,ss+.15),ylim=(1.8,3.2));
for n,s,t in zip('ABCD',[0,ss,ss,0],[TH,TH,TL,TL]):axs[1].annotate(n,(s,t),xytext=(4,4),textcoords='offset points')
fig.tight_layout();save(fig,'vdw25')
# Explicitly labeled consistent piezoelectric alternative, plus literal EOS.
fig,axs=plt.subplots(1,3,figsize=(8,2.6));T_H=2.;T_L=1.;C=1.;k=1.;pA=3.;pB=2.;pC=np.sqrt(pB**2-2*np.log(2));pD=np.sqrt(pA**2-2*np.log(2))
xx=np.linspace(0,3,100);axs[0].plot(xx,xx,c=blue,lw=1.8);axs[0].text(1.4,1.7,'both isotherms',fontsize=8,rotation=35);axs[0].set(xlabel='P (scaled)',ylabel='K P (scaled)',title='Printed constant K');axs[0].text(.05,.9,'No finite loop',transform=axs[0].transAxes,fontsize=8)
for a,b,fn in [(pA,pB,lambda p:T_H+0*p),(pB,pC,lambda p:T_H*np.exp((p*p-pB*pB)/2)),(pC,pD,lambda p:T_L+0*p),(pD,pA,lambda p:T_L*np.exp((p*p-pD*pD)/2))]:
 pp=np.linspace(a,b,100);yy=pp*fn(pp);axs[1].plot(pp,yy,c=green,lw=1.6);i=50;axs[1].annotate('',xy=(pp[i+6],yy[i+6]),xytext=(pp[i-6],yy[i-6]),arrowprops=dict(arrowstyle='->',color=green))
for lab,p,t in zip('ABCD',[pA,pB,pC,pD],[T_H,T_H,T_L,T_L]):axs[1].annotate(lab,(p,t*p),xytext=(4,4),textcoords='offset points')
axs[1].set(xlabel='P (scaled)',ylabel='K(T) P (scaled)',title='Consistent K = kT',xlim=(1.2,3.3),ylim=(1,6.7));ds=(pA*pA-pB*pB)/2
axs[2].plot([0,ds,ds,0,0],[2,2,1,1,2],c=green,lw=1.6)
for a,b in [((0,2),(ds,2)),((ds,2),(ds,1)),((ds,1),(0,1)),((0,1),(0,2))]:
 a=np.array(a);b=np.array(b);axs[2].annotate('',xy=a+.6*(b-a),xytext=a+.4*(b-a),arrowprops=dict(arrowstyle='->',color=green))
for lab,s,t in zip('ABCD',[0,ds,ds,0],[2,2,1,1]):axs[2].annotate(lab,(s,t),xytext=(4,4),textcoords='offset points')
axs[2].set(xlabel='S - S_A (scaled)',ylabel='T (scaled)',title='Reversible cycle',xlim=(-.35,ds+.5),ylim=(.8,2.25));fig.tight_layout();save(fig,'piezo_consistent')
# qualitative alternatives in g(x) for 2025 F1; strictly convex solid, no miscibility gap.
fig,axs=plt.subplots(1,2,figsize=(5.7,2.3));x=np.linspace(0,1,501);gsolid=500*(x-.5)**2;axs[0].plot(x,gsolid,c=green);axs[0].set_title('Lower T: convex solid');axs[1].plot(x,gsolid,c=green,label='solid');# same curvature shifted center creates two tangent compositions
# choose quadratic pair with centers .3,.7, offset selected to intersect at .5
# gL-gS linear in x; pure A favors L at intermediate T, pure B solid
s=500*(x-.7)**2;li=500*(x-.3)**2;axs[1].cla();axs[1].plot(x,s,c=green,label='solid');axs[1].plot(x,li,c=blue,label='liquid');axs[1].hlines(0,.3,.7,color=red,lw=1.8);axs[1].scatter([.3,.7],[0,0],c=red,s=12);axs[1].legend(frameon=False,fontsize=8);axs[1].set_title('Intermediate T: one tangent')
for ax in axs:ax.set(xlabel='$x_K$',ylabel='g (arb.)',xlim=(0,1));ax.set_yticks([])
fig.tight_layout();save(fig,'feldspar_alt_g25')
