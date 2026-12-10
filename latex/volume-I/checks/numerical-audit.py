"""Independent arithmetic/model checks for selected results in MT202 v1.1.
Uses original HW9/10/11 and 2021 Final Q5 values and displayed manuscript inputs.
This is not a check of all worked examples or of every source transcription.
"""
import math
import numpy as np
from scipy.optimize import brentq
R=8.314

def check(name,v,expected,rtol=0.003,atol=1e-10):
    assert math.isclose(v,expected,rel_tol=rtol,abs_tol=atol),(name,v,expected)
    print(f'{name}: {v:.9g} (book {expected:g})')
check('Ch1 molar volume',.00055/(100/58.44+150/342.30+500/18.015),1.84e-5)
check('Ch1 isothermal work magnitude',101325*.0224*math.log(2),1573.22)
check('Ch2 energy partition T',2500/(10.5*R),28.64)
check('Ch3 HCl initial moles',10/(.1*36.46+.9*18.015),.5035)
check('Ch6 irreversible gas entropy, p.52',1.5*R*math.log(.8)+R*math.log(1.6),1.12,rtol=.01)
check('Ch7 Carnot heat input',R*600*math.log(2),3457.7)
# Independent entropy closure for Curie-type figure, S=C ln T - X^2/2.
C=1/math.log(2); A=(3,1); B=(2,1); D=(math.sqrt(7),.5); E=(math.sqrt(2),.5)
S=lambda q:C*math.log(q[1])-q[0]**2/2
check('Fig7.2 adiabatic B-C entropy difference',S(B)-S(E),0)
check('Fig7.2 adiabatic D-A entropy difference',S(D)-S(A),0)
check('Fig7.2 engine efficiency',1-.5, .5)
check('Ch10 steam expansion work kJ/kg',101325/.597/1000,169.7)
check('Ch10 iron quench enthalpy',34*(1185-1373)-900+38*(273-1185),-41948)
check('Ch13 magnetic slope',4*9.274010e-24/(1.380649e-23*math.log(2)),3.88)
check('Fig14.1 partial volume m=.05',69.92*(.05-.07),-1.3984)
check('Fig14.1 partial volume m=.1',69.92*(.1-.07),2.0976)
check('Ch15 osmotic pressure MPa',-R*298/18.015e-6*math.log(1-.0216)/1e6,3.00)
check('Ch15 concentration cell V',R*298/96485*math.log(4),.0356,rtol=.01)
# Ternary barycentric solution, actual HW10 Q4.
f=np.linalg.solve(np.array([[.1,.5,.9],[.1,.25,.05],[1,1,1]]),[.6,.2,1]); assert np.allclose(f,[0,.75,.25]);print('Fig16.3 fractions alpha, beta, gamma:',f)
# Independent solve of the two equalities for ideal Au-Pt.
ka=math.exp(2955*4.1858*(1-1800/1336)/(R*1800)); kb=math.exp(4700*4.1858*(1-1800/2042)/(R*1800));
l,s=np.linalg.solve([[ka,-1],[-kb,1]], [ka-1,0]);check('Fig16.4 liquid Pt',l,.596794758);check('Fig16.4 solid Pt',s,.697406348)
# Regular solution: common tangent and spinodal at t=.7.
t=.7; g=lambda x:x*(1-x)+t/2*(x*math.log(x)+(1-x)*math.log(1-x)); gp=lambda x:1-2*x+t/2*math.log(x/(1-x)); b=brentq(gp,1e-10,.499); sp=(1-math.sqrt(1-t))/2
assert abs(g(b)-g(1-b))<1e-12 and abs(gp(b))<1e-9 and b<sp<.5 and abs(-2+t/(2*sp*(1-sp)))<1e-10
print('Figs17.3-4 binodal and spinodal at 0.7 Tc:',b,1-b,sp,1-sp)
# Brute-force lower supporting segments (not the stack algorithm used in book).
def supporting(xs,ys):
    pts=[]
    for i in range(len(xs)):
      for j in range(i+1,len(xs)):
        m=(ys[j]-ys[i])/(xs[j]-xs[i]); line=ys[i]+m*(xs-xs[i]);
        if np.all(ys>=line-1e-10): pts.extend([i,j])
    return sorted(set(pts))
x=np.array([0,.2,.25,1/3,.5,2/3,.75,.8,1]); y=np.array([0,-1.8/5,-2.5/4,-2.6/3,-3/2,-2.2/3,-2/4,-1.875/5,0]); assert supporting(x,y)==[0,4,8]; print('Fig18.3 HW11 lower support vertices: X, XY, Y')
x=np.array([0,.3,.5,.6,.625,2/3,5/7,10/13,1]);y=np.array([0,-.5,-2.3,-2.5,-2.2,-2.5,-2.3,-1.4,0]);assert supporting(x,y)==[0,2,3,5,6,8];print('Fig18.4 2021 Final lower support vertices: V, VO, V2O3, VO2, V2O5, O')
check('Ch18 AB vs ideal crossover K',5000/(R*math.log(2)),868)
check('Fig19.7 Zn-rich phase fraction',(.50-.165)/(.984-.165),.409)
# All three assumed peritectics must bracket their product.
for L,P,S in [(.4,2/3,.75),(.62,.75,7/9),(.72,7/9,5/6)]: assert L<P<S
print('Fig19.5 assumed peritectic compositions satisfy mass balance')
check('Fig19.8 illustrative liquid xB',(70-42)/(70-25),.62222222)
check('Fig19.8 illustrative gas yB',25/42*(70-42)/(70-25),.37037037)
check('Ch20 entropy compensation T',4000/(R*math.log(2)-3),1450)
check('Ch21 CZTS pair fraction',math.exp(-.2/(8.61733e-5*298)),4.15e-4)
check('Ch21 Al vacancy fraction at 933 K',math.exp(19/R-74000/(R*933)),7.07e-4,rtol=.01)
check('Fig21.6 Arrhenius intercept',19/R,2.2853)
check('Ch22 DSC heat capacity J/g/K',.002/(10/60)/.01,1.2)
check('Ch22 voltage',600000/(2*96485),3.11)
print('All checks passed.')
