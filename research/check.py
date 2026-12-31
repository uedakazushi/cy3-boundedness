"""Check auxiliary identities in both manuscripts. Python 3.10+ and SymPy."""
from fractions import Fraction as F
from math import comb, isqrt
from sympy import symbols, Rational as R, expand, simplify

C0 = 1600
C = 8*C0
A = 12*C
gamma = F(1, 6*C)
u = F(1,A)
a, b, c = F(88,100), F(48,100), F(635,1000)
assert 1-F(40,41)**3 < min(b**2*(1-a**3), (c**3-b**3)/2)
assert F(123*3,1)/(a-c) < C0
assert (1+C*u)/(gamma-u) == 13*C
assert 13 < 16
assert u*(6*C+3+3+2)+u*u/A < F(501,1000)
assert F(1,18)+F(2,81)<F(1,6)
assert F(8,9)+F(1,4) > (1+F(5,256))**2
assert 5 > (2+F(28,128))**2
assert A > 3*128**2
for l in range(24):
    assert (-100*l-20*l**3)%24 == 0

# Each graph weight, after averaging the two upper slopes.
for n in range(1,501):
    assert sum((n-i+1)*max(2*i-n,0)*12 for i in range(n+1)) >= n*comb(n+2,2)
# Coefficients of the symmetric-power RR calculation by sums over monomials.
x = (1,2,-3)
c2 = -7
c3 = -6
for m in range(1,61):
    weights = [i*x[0]+j*x[1]+(m-i-j)*x[2]
               for i in range(m+1) for j in range(m-i+1)]
    assert len(weights)==comb(m+2,2) and sum(weights)==0
    assert F(sum(y*y for y in weights), 2*len(weights)) == -F(c2*m*(m+3),12)
    assert F(sum(y**3 for y in weights),6*len(weights)) == F(c3*m*(m+3)*(2*m+3),120)

# Hodge discriminant, Chern character, Clifford step.
n,e,z,alpha,delta,cx,t,j = symbols("n e z alpha delta cx t j")
L_P = z+(n+alpha)*e/2
P_sq = z*z/e-delta+(n+alpha)*z+(n+alpha)**2*e/4
ch3 = P_sq/2-n*L_P/2+n**2*e/6
assert simplify(ch3-((z*z/e-delta)/2+alpha*z/2+alpha**2*e/8+n*n*e/24))==0
chi = n**2*e/6+n*cx/12 + (t*t*e-delta-n*t*e)/2
r0 = n**2*e/24+n*cx/12-delta/2
assert expand(chi-r0-e*(t-n/2)**2/2)==0
assert simplify(chi+chi.subs(t,n-t+j)-2*r0-j**2*e/4-e*(t-(n+j)/2)**2)==0
assert expand(2*r0+j**2*e/4-j*(n+j)*e/2-2
              -((n*n/12-j*n/2-j*j/4)*e+n*cx/6-2-delta))==0
assert (R(50**2,12)-100-4)*50 == R(15650,3)
assert R(50**2,24)-100-4 == R(1,6)
# The semigroup argument for the filling blocks in illustrative small cases.
for a0 in range(2,10):
    for parity in [0,1]:
        r = 2*a0-parity
        s = r+2
        for k in range(r*s, r*s+2*r+4):
            if k%2 and not parity:
                continue
            assert any((k-i*r)%s==0 for i in range(k//r+1))
# Hyperbolic correction and the possible parity of the square.
for q0 in (2, 6, 42, 258):
    for w2 in (-7, 0, 8):
        for vw in (-11, 0, 5):
            for N in range(2000 + w2 % 2, 10000, 2):
                m = isqrt(N // q0)
                base = w2 + 2*m*vw - q0*m*m
                residual = (-N-base)//2
                step = 1 + isqrt(abs(residual))
                quotient, remainder = divmod(residual, step)
                assert 0 <= remainder < step and abs(quotient) <= step
                assert base + 2*(step*quotient + remainder) == -N
print("Auxiliary equalities and finite checks passed.")
