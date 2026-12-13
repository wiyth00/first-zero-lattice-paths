"""Symbolic algebra check for Sections 3-5. Requires SymPy.
This checks coefficients, not the analytic error estimates.
"""
import sympy as s
t,z,r,e,L = s.symbols("t z rho epsilon L")
n, m = 1/e, r/e
N=n*m
x=N/z
k=x+(m-1)/2

def trunc(expr, order=3):
    return s.series(expr, e, 0, order).removeO().expand()

def check(expr, target):
    assert s.simplify(expr-target)==0, (expr,target)

# S_k(t) divided by its highest-index binomial. Terms indexed i>=4
# have valuation >=4 in epsilon, before multiplication by n.
ratios=[trunc(s.prod((m-j)/(k-m+1+j) for j in range(i)),4)
        for i in range(1,4)]
a,b,c=[sum(t**i * ratios[i-1].coeff(e,j) for i in range(1,4))
       for j in range(1,4)]
logRatio=a+e*(b-a**2/2)+e**2*(c-a*b+a**3/3)
# Sum powers of the midpoint offsets directly.
j=s.symbols('j',integer=True)
center=0
for d in (2,4):
    v=s.symbols("v",positive=True,integer=True)
    moment=s.summation(((v-1)/2-j)**d,(j,0,v-1)).subs(v,m)
    center-=n*moment/(d*x**d)
local=trunc(center+logRatio)
leading=local.coeff(e,0)
p1=local.coeff(e,1)
q=local.coeff(e,2)
check(leading,t*z-r*z**2/24)
check(p1,(t+t**2)*z**2/2)
check(q,(s.Rational(1,24)-t/2-t**2)*z**2/r+
      (t/4+t**2/2+t**3/3)*z**3-r*z**4/320)
g=s.exp(leading)
p2=s.expand(q+z**2*s.diff(g,z,2)/(2*r*g))
check(p2,((1/r-1)/24-(t+t**2)/(2*r))*z**2+
      t*(1+t)*(1+2*t)*z**3/6+r*z**4/2880)
factorials=(1-n)/2*s.log(1-e)+1/(12*N)-n/(12*m)+n/(360*m**3)
logPart=leading+e*p1+e**2*p2+factorials
diagonal=trunc(logPart.subs({r:1-e,t:1,z:L}))
beta=25*L**2/24-s.Rational(1,3)
gamma=beta**2/2-s.Rational(29,360)-L**2+L**3+L**4/2880
check(diagonal.coeff(e,0),L+s.Rational(5,12)-L**2/24)
check(diagonal.coeff(e,1),beta)
check(diagonal.coeff(e,2)+beta**2/2,gamma)
print("Local expansion, grid correction and diagonal coefficients agree.")
print("beta =",beta)
print("gamma =",gamma)
