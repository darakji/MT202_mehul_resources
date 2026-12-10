from math import log, exp, sqrt, isclose
R=8.314; F=96485.; pa=101325.; p=2600/(2000/3+300); A=500*(p/3)**(2/7); B=300*(p/2)**(2/7)
print('M1 Q2: gravitational energy change (J)', -60*9.8*6000)
print('M1 Q4: p (atm)',p,'isentropic trial T (K)',A,B,'weighted total',4*A+2*B)
print('admissible T bounds',A,(2600-2*B)/4,B,(2600-4*A)/2,'diathermal T',2600/6)
kH=.097*F/((56/9-56/8)*1e-6); kF=.150*F/((56/8.5-56/8)*1e-6)
T=298*exp((-119*pa+kF*log(298/1185))/(kH-kF)); P=120*pa+kH*log(T/298)
assert isclose(P,pa+kF*log(T/1185),rel_tol=1e-12)
print('M2 Q1: p(400 K), Pa',120*pa+kH*log(400/298),'formal triple',T,P)
a,b=3.,2.; c=sqrt(b*b-2*log(2)); d=sqrt(a*a-2*log(2)); S=lambda T,r:log(T)-r*r/2
assert isclose(S(2,b),S(1,c),abs_tol=1e-12) and isclose(S(2,a),S(1,d),abs_tol=1e-12)
Qh=2*(S(2,b)-S(2,a)); Ql=S(1,d)-S(1,c)
print('M2 Q2: isentropic endpoints',c,d,'Qh, Ql, eta',Qh,Ql,(Qh+Ql)/Qh)
T1=1/(1/900+R/800*log(.99)); assert abs(800*(1-T1/900)-R*T1*log(.99))<1e-9
print('M3 Q1: dilute leading',900+R*900**2*.01/800,'approx reciprocal',1/(1/900-R*.01/800),'exact log',T1)
print('M3 Q3: toy threshold approximate/exact (V)',R*298*.03/F,-R*298*log(.97)/F)
