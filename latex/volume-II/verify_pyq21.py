"""Independent numerical checks for 2021 exam batch."""
import math, numpy as np
R=8.314;p0=101325.;n=np.array([5.,2.]);ti=np.array([400.,200.]);pi=np.array([5.,2.])*p0;vi=n*R*ti/pi
pf=R*np.dot(n,ti)/vi.sum(); tf=np.dot(n,ti)/n.sum();vf=n*R*tf/pf
S=lambda t,v: np.sum(n*R*(2.5*np.log(t/ti)+np.log(v/vi)))
assert abs(pf/p0-4)<1e-10
print('M2 Q5(ii):',tf,pf/p0,S(tf,vf))
t=298.;v=n*R*t/p0; du=2.5*R*np.dot(n,t-ti);w=-p0*(v.sum()-vi.sum());q=du-w
print('M2 Q5(iii):',du,w,q,S(t,v),-q/t,S(t,v)-q/t)
a=6007/(-1.6e-6);b=40657/(2182e-6);T=math.exp((a*math.log(280)-b*math.log(380))/(a-b)); p=p0+a*math.log(T/280);assert abs(p-(p0+b*math.log(T/380)))<1e-4;print('M2 Q4:',T,p,p/p0)
print('M2 Q2 entropy',10*R*math.log(.5))
k=8.617333262e-5;print('Final Q4:',math.exp(-.2/(k*298)),k*298*math.log(2))
# Independent supporting-line hull enumeration, all points above each accepted line.
x=np.array([0,3/10,1/2,3/5,5/8,2/3,5/7,10/13,1]); e=np.array([0,-.5,-2.3,-2.5,-2.2,-2.5,-2.3,-1.4,0]);edges=[]
for i in range(len(x)):
 for j in range(i+1,len(x)):
  line=e[i]+(e[j]-e[i])/(x[j]-x[i])*(x-x[i]);
  if np.all(e>=line-1e-10):edges.append((i,j))
print('Final Q5 supporting edges',edges);assert edges==[(0,2),(2,3),(3,5),(5,6),(6,8)]
print('Final Q7 conditional bounds kJ/mol:',.5*R*2000*math.log(101325)/1000,228.61-R*600*math.log(99)/1000)
print('Final Q9:',100*math.log(2),-100*(.1*math.log(.1)+.9*math.log(.9)))
# Check entropy equality on the two calculated adiabats.
C=1/math.log(2);m=np.array([3,2,math.sqrt(2),math.sqrt(7)]);t=np.array([1,1,.5,.5]);s=C*np.log(t)-m*m/2;assert abs(s[0]-s[3])<1e-12 and abs(s[1]-s[2])<1e-12;print('Final Q6 entropy',s)
