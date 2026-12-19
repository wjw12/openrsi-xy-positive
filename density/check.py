"""Rational checks on the analytical bounds. No dependencies."""
from fractions import Fraction as F
from math import exp
beta = F(1, 200)
a = beta/2
s = 4*a + 4*a + a/4
A = s**4/(1-s)
H = (F(21,19)**4)*(F(133,117)**2)
h = 2/(3-F(1,27))
decay = F(17,8)**2*a*a - (F(17,8)*a)**4/2 - a*a - A
children = A * (3+s/(1-s))
print("s, A, children", float(s), float(A), float(children))
print("proposal H, amplitude", float(H), float(2*h*h))
print("phase decay per site >=", float(decay))
assert H < 2 and 2*h*h < 1 and children < F(1,10**6)
assert decay > F(2178,10**8)
for L in (8,16,32,64,96,128):
    print("phase upper bound",L,exp(-float(decay)*L**3))
for t in (4*a,a/4):
    lower = t*(1-a*a)/(1+A)**2
    upper = t+s**3/(1-s)
    print("mean interval",float(lower),float(upper))
    print("direct variance interval",float(F(41,9)**2-upper**2),float(F(41,9)**2-lower**2))
    print("conditional variance interval",float(lower*(1-lower)),float(upper*(1-upper)))
