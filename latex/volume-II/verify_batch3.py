"""Recompute central numerical answers using original homework constants."""
import math
R=8.314
atm=101325
q=100/56*(34*(1185-1373)-900+38*(273-1185))
w=R*300*math.log(15)
wv=atm/.597
u=87000-2*R*1200
a=2010/(270*1.09e-3*1.58e-4); b=-1.35e7
T=(270*a-273.15*b)/(a-b)
B=156000/R
Tli=(19314-B)/(13.049-B/1620)
ps=math.exp(12.5-30671/1500)*atm
N=100/107.8682
Tsea=1/(1/289.15-R/40600*math.log(1.2))
Td=1/(1/301.15-R/40600*math.log(.6))
results={'HW7 Q1 deltaH J':q,'HW7 Q1a ice g':-q*18/6048,'HW7 Q2 W J':w,'HW7 Q2 dS J/K':-w/300,'HW7 Q3 work delivered J/kg':wv,'HW7 Q3 percent':100*wv/2261000,'HW7 Q3a deltaU J/kg':2261000-wv,'HW7 Q4a U J/reaction mol':u,'HW7 Q4b T K':1200-u/(4*(33-R)),'HW7 Q7 pressure increment Pa':4810/.55e-6*math.log(620/600),'HW7 Q8 pressure increment Pa':334000/(-9.05e-5)*math.log(266.15/273.15),'HW8 Q1 gas fraction':(24.2-6.75)/25.1,'HW8 Q3 T K':T,'HW8 Q3 p Pa':atm+a*(T-270),'HW8 Q4 p atm':math.exp(B*(1/1620-1/1000)),'HW8 Q4 T triple K':Tli,'HW8 Q4 p triple atm':math.exp(13.049-19314/Tli),'HW8 Q5 saturation Pa':ps,'HW8 Q5 gas fraction':ps/(R*1500*N),'HW8 Q6 warming K':Tsea-289.15,'HW8 Q7 trial RH':.6*math.exp(40600/R*(1/288.15-1/301.15)),'HW8 Q7 dew point C':Td-273.15}
assert math.isclose(atm+a*(T-270),atm+b*(T-273.15),rel_tol=1e-10)
assert math.isclose(13.049-19314/Tli,B/1620-B/Tli,rel_tol=1e-10)
assert math.isclose(math.exp(40600/R*(1/301.15-1/Td)),.6,rel_tol=1e-10)
for k,v in results.items(): print(f'{k}: {v:.10g}')
