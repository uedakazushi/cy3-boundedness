"""Check auxiliary identities for the boundedness manuscripts listed in README.md. Python 3.10+ and SymPy."""
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb, gcd, isqrt
from sympy import symbols, Rational as R, expand, simplify, integrate, diff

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
# Wronskian thresholds with a pencil on the ramification surface.
for gamma_max, k in [(F(10),22), (F(73,64),17)]:
    beta = F(7,2) + gamma_max/4
    assert max(s*(s-2)+(s-1)*beta+5*comb(s-1,2)
               for s in [2,3]) == 15+gamma_max/2 < k-1
assert 8*17 == 136 and 136*(F(136**2,12)-272-4) == F(516256,3)
# Pell solutions, including the first and subsequent permissible heights.
j = 1
m = 0
for _ in range(50):
    last = m
    j, m = 3*j+4*m, 2*j+3*m
    assert j*j-2*m*m == 1 and 2*j <= 3*m
    assert 2*m*j <= 108*max(1,last)**2 and m <= 6*max(1,last)
# Recover a hyperbolic basis from y of square -2ab, in U+U.
def pairing(x, y):
    return sum(x[i]*y[i^1] for i in range(4))
for b0 in range(1,121):
    for a0 in range(1,b0+1):
        if gcd(a0,b0) != 1:
            continue
        ca = pow(b0,-1,a0)
        cb = a0*(b0*ca-1)
        y = (1,-a0*b0,0,0)
        uu = (ca,cb,a0,-ca*cb//a0)
        assert all((b0*x-z)%a0 == 0 for x,z in zip(uu,y))
        vv = tuple((b0*x-z)//a0 for x,z in zip(uu,y))
        assert pairing(uu,vv)==1 and pairing(uu,uu)==pairing(vv,vv)==0
        for ee in (2, 6, 136, 272):
            kk, rr = divmod(a0,ee)
            adj = 2*a0*b0+2*kk*a0-kk*kk*ee
            assert adj%2 == 0 and adj == 2*a0*b0+(a0*a0-rr*rr)//ee
# The fixed quadratic irrational and the coefficient of its inverse radius.
p0,q0 = 1,1
for _ in range(64):
    prev = q0
    p0,q0 = p0+2*q0,p0+q0
    assert abs(p0*p0-2*q0*q0)==1 and gcd(p0-q0,q0)==1
    assert 0 < 2*(p0-q0) <= q0 and 2*q0<=5*prev
assert (1+F(1,4*136))*F(25,8)<4

# Curves of arbitrary degree.  Deficiencies occur at u=i+4j < b/(m*d).
q, r, i, m, h, s, y, w = symbols("q r i m h s y w")
b = h*(4*q+r)
bound = (m+i)*b + 4*q*b - 4*h*(q*i+2*q*(q-1))
assert expand(bound - b**2/(2*h) - (m+2)*b - h*r*(i-2-r/2)) == 0
for deg_surface in range(1,14):
    for deg_curve in range(1,301):
        tau = F(deg_curve,deg_surface)
        q0 = ceil((tau-2)/4)  # nearest integer to tau/4, ties down
        rem = tau-4*q0
        i0 = 3 if rem == 2 else 2
        assert -2 < rem <= 2 and rem*(i0-2-rem/2) <= 0
        assert 0 <= q0 and i0+4*(q0-1) < tau < i0+4*q0
        deficit = sum(4*(deg_curve-u*deg_surface) for u in range(i0,i0+4*q0,4))
        assert ((1+i0)*deg_curve+deficit
                <= F(deg_curve**2,2*deg_surface)+3*deg_curve)
# Residual identity, endpoint estimates and the decreasing quadratic.
x0 = s-y
Aw = R(3,2)+s*w-s/2+1/(2*w)
excess = (m+R(3,2))*y-(m-1)*y**2/(2*m)-(y-m)*x0
assert simplify(excess-y*(Aw.subs(w,m/y)-x0/2)) == 0
Am = Aw.subs(w,m/s)
s0 = m*(m-2)/6
P = m*(m-2)*(16-m)*(m+1)/72
assert simplify((s*Am).subs(s,s0)-P) == 0
assert max(Am.subs({s:s0.subs(m,j0),m:j0}) for j0 in range(5,17)) == 6
assert max(P.subs(m,j0) for j0 in range(10,17)) == R(260,3)
assert simplify((s*Am).diff(s).subs(s,s0).subs(m,q+10)
                + (q**2+11*q+3)/6) == 0
assert 6+(7-F(3,2))*16 < 96

# Sections on B in |m A| on a surface G with K_G=A, v=A^2 >= 512.
x, l, ell, t, v, cc, u, N = symbols("x l ell t v cc u N")
def rr3(t):
    return v*t**3/6 + cc*t/12

assert expand(rr3(t)-rr3(t-1)-rr3(1)-v*t*(t-1)/2) == 0
assert expand(rr3(t)+rr3(m-t)-rr3(m)-m*v*t*(t-m)/2) == 0
tail = m*x-m**2/2 + (m-l)*(m-ell)/2 - x*(x-1)/2
assert expand(tail+(l-x)*(m-(l+x)/2)+(m-l)*(ell-l)/2-x/2) == 0
m0, v0 = 1024, 512
assert (m0//4)*(m0//4-1) > 5*m0
assert F(8,v0) < F(1,50)
assert F(7,4)+F(1,2*m0)+F(1,v0) < F(176,100)
assert 8*(F(1,4)-F(1,2*m0)) > F(176,100)
assert 1+F(14,m0)+F(1,v0) < F(102,100)
assert 5*(F(1,4)-F(9,2*m0)) > F(104,100)
assert F(512,63)**3 < 2*m0
assert F(64,m0-3*64) == F(1,13)
# At the left endpoints, (a*ell-3/2)^2 >= 2*y+1/4, then increasing faster.
for L, a0, b0 in [(8,F(3,4),F(6,5)), (64,F(7,20),3), (256,F(7,20),11)]:
    assert (a0*L-F(3,2))**2 >= 2*b0*L+F(1,4)
    assert (a0*L-F(3,2))*a0 > b0
    assert 1-a0-F(65,64*L) > (F(64,m0) if L==8 else F(1,2)+F(6,m0))

# m=8^{-1}n.  Products lift in degree 2k with all minors of degree 4k < m.
for n1 in range(8*m0,8*m0+128):
    M0 = F(n1,8)
    k0 = 4*((M0-1)//16)
    assert 4*k0 < M0 and 5*(k0-1) >= M0
    center = (M0+1)//2
    assert 0 <= min(center,M0-center)
    assert max(center,M0-center)+F(1,16) <= M0/2+1
assert F(1,65536)+F(18,m0**2) < F(1,30000) < F(1,800)
assert F(8*comb(11,3)*5,30000) == F(22,100)
n0 = 8*m0
assert 1-F(72,100)-F(13,n0) > F(1,4)
assert 1-F(1,1024)-F(13,n0) >= F(255,256)
assert F(256,255)*(1+F(1,n0)) <= F(101,100)
assert F(128,255)*(1+F(1,2048*n0))+F(2*128,255*n0) < F(51,100)
# Complete intersection of degrees p and q, pq=n, D=C-L.
p, q = symbols("p q")
n = p*q
assert expand(n*(n+1-p-q)-(n-p)*(n-q)) == 0

# Weighted genera.  Grouping by signed weight and passing to the two signs.
for a1,a2,a3 in product(range(-4,5),repeat=3):
    B0 = abs(a1)+2*abs(a2)+3*abs(a3)
    Q0 = a1**2+2*a2**2+3*a3**2
    deg0 = a1+2*a2+3*a3
    assert abs(deg0) <= B0 <= Q0 <= B0**2 and (deg0-Q0)%2 == 0
    assert (deg0 == Q0) == all(i0 in (0,1) for i0 in (a1,a2,a3))
    # One block of numerical degree one, remaining two blocks of degree >= 2.
    b_pos, b_neg = (B0+deg0)//2, (B0-deg0)//2
    assert (2*a1**2+(2*a2)**2+(3*a3)**2
            <= 2*max(b_pos,b_neg)**2+min(b_pos,b_neg)**2)
assert 77*F(256,255)**2 < 8192
assert F(1,8192)+F(1,8192)**3 < F(1,4096)

# Congruence windows: do all rounding with integers.
def ceil_root_ratio(numerator,denominator):
    z0 = isqrt(numerator//denominator)
    return z0 + int(z0*z0*denominator < numerator)

for d0 in (1,2,3,5,6,7,13,101,1000):
    for n1 in (10**6*d0-1,10**6*d0,10**6*d0+1,10**8*d0+17):
        q0 = ceil_root_ratio(n1,4*d0)
        defect = q0*(q0+1)*d0-F(q0*q0*d0,n1)
        assert F(n1,4) <= defect <= F(3*n1,4)
        assert n1 >= 64*q0*d0+4
        for p0 in (1,2):
            l0 = p0*ceil_root_ratio(n1,2*d0*p0*(1+p0))
            shift = l0*d0*(1+p0+l0+l0//p0)
            N0 = 2*n1*l0*d0-shift
            assert n1 >= 128*l0*d0+4
            assert F(n1,2) <= shift <= F(2*n1,3)
            assert F(4*n1,3) <= N0%(2*n1) <= F(3*n1,2)
            assert N0 > 0 and N0%2 == 0
            assert F(2*p0,p0+1) == F(1,2)*4/(1+F(1,p0)) <= F(4,3)
# Serre extensions: compare the HRR coefficients to a direct weight sum.
def weak_compositions(m0,r0):
    if r0 == 1:
        yield (m0,)
    else:
        for j0 in range(m0+1):
            for tail in weak_compositions(m0-j0,r0-1):
                yield (j0,)+tail

for rank0 in range(2,7):
    roots0 = tuple(range(1,rank0))+(-rank0*(rank0-1)//2,)
    assert sum(roots0) == 0
    for m0 in range(1,10):
        weights0 = [sum(i*j for i,j in zip(w,roots0))
                    for w in weak_compositions(m0,rank0)]
        assert len(weights0) == comb(m0+rank0-1,rank0-1)
        assert sum(weights0) == 0
        ratio2 = F(m0*(m0+rank0),rank0*(rank0+1))
        ratio3 = ratio2*F(2*m0+rank0,rank0+2)
        for power0,ratio0 in ((2,ratio2),(3,ratio3)):
            assert (sum(w**power0 for w in weights0)
                    == ratio0*len(weights0)*sum(w**power0 for w in roots0))

# Bounds on a very general section, ampleness and jets in the projective bundle.
assert F(31,10)**2 > 9+F(1,4*24**3)+F(31,10)*F(1,4*24)
assert F(31,10)*F(3,2) < F(24,5) and F(24,5)**2 < 24
assert F(1,24) < F(2,5)
z0,a0,t0 = symbols("z0 a0 t0")
jet0 = integrate(z0**2/2*(a0-t0-5*a0*z0/3),(z0,0,R(1,2)))
assert simplify(jet0-(3*a0/8-t0)/48) == 0
assert F(9,24) == F(3,8)
assert 24*F(256,255) < 25
assert F(256,255)**2/2+F(13,2)*F(256,255) < 8
assert 8192-14-64 > 7

# Centered Chern characters, the elementary transform, and the simplex bound.
r0,l0,d0,a0,b0,c0 = symbols("r0 l0 d0 a0 b0 c0")
def centered_chern(rk1,c11,c21,c31):
    return (c21-c11**2/(2*rk1),c31-c11*c21/rk1+c11**3/(3*rk1**2))
assert all(simplify(i-j) == 0 for i,j in zip(
    centered_chern(r0,a0,b0,c0),
    centered_chern(r0,a0+r0*l0,b0+l0*a0+r0*l0**2/2,
                   c0+l0*b0+l0**2*a0/2+r0*l0**3/6)))
for denom in range(1,18):
    for size in range(1,16):
        alpha0 = F(1,denom*size)
        assert size*alpha0*(8-alpha0) >= F(7,denom)
# The elementary integral after integration by parts.
assert simplify(diff(z0/(1+z0**2)**R(1,2),z0)-(1+z0**2)**(-R(3,2))) == 0
pi_upper = F(22,7)
assert 8*pi_upper**2*F(25,24) < 83
assert 32*pi_upper**4*25**2 < 1400**2
assert F(1400*5,2)*2 == 7000

# All curves on the threefold. Test the lower bound from symbolic jets,
# the exterior power coefficient and the numerical absorption.
for rk1 in range(2,14):
    j1 = integrate(z0**rk1*(a0-t0-F(rk1+3,rk1+1)*z0*a0),(z0,0,R(1,2)))
    assert simplify(j1-(a0*F(rk1+1,2*(rk1+2))-t0)
                    /((rk1+1)*2**(rk1+1))) == 0
    assert F(rk1+1,2*(rk1+2))-F(1,24) >= F(1,3)
    ws1 = list(range(1,rk1))+[-rk1*(rk1-1)//2]
    for l1 in range(1,rk1):
        assert (sum(sum(c1)**2 for c1 in combinations(ws1,l1))
                == comb(rk1-2,l1-1)*sum(w1*w1 for w1 in ws1))
    assert F(1,10**7*2**rk1) < F(1,3*2**(rk1+1))
    for size in (1,2,5,10):
        assert comb((rk1+1)*size+rk1-1,rk1-1) < 3*comb(rk1*size+rk1-1,rk1-1)
assert F(1400**2,10**7*4) < F(1,4)
assert F(31**2,20**2*24) < F(1,4)
for size in range(1,21):
    assert comb(5*size+2,2) <= 25*comb(size+2,2)
assert F(6*1500,4) < 2300
assert (3*pi_upper*2300*9)**2*2 < 10**12//4
assert 6*pi_upper*2300 < 44000

# Simultaneous point terms with rational square roots of the weights.
for ni in product(range(4), repeat=3):
    nt = sum(ni)
    for yi in ((F(1,7),F(3,2),F(4)),(F(1),)*3,(F(2),F(1,2),F(1))):
        left0 = sum(n/y**2 for n,y in zip(ni,yi))
        left0 *= sum(n*y for n,y in zip(ni,yi))**2
        assert left0 >= nt**3
for total in range(1,15):
    for nlayer in range(1,min(6,total)+1):
        for layers in weak_compositions(total-nlayer,nlayer):
            assert sum(i*(u+1) for i,u in enumerate(layers)) <= comb(total,2)
assert F(1,18)+F(2,81) < F(1,6)
assert 2*(1+F(C,A))+1 <= 4

# The surface obstruction and normalized length calculation in Section 15.
# In I^j the j by j rectangle over a maximal standard monomial loses at
# least j(j-1)/2 monomials in addition to all rectangles outside the staircase.
for j2 in range(1,36):
    assert sum(s2+t2 >= j2 for s2 in range(j2) for t2 in range(j2)) == j2*(j2-1)//2
k2,r2,u2,j2,v2,w2,q2,y2,s2 = symbols("k2 r2 u2 j2 v2 w2 q2 y2 s2")
Ddeg = k2*j2*r2**2
p2 = 2+k2*j2*(j2+k2)*r2**3
assert simplify(k2*r2*u2*(p2+v2*Ddeg)/Ddeg**2
                - u2*(1+k2/j2+2/(k2*j2**2*r2**3)+v2/(j2*r2))) == 0
deg2 = q2*k2*r2*y2
assert simplify((deg2*q2*s2-deg2**2/(k2*r2))/(q2**2*k2*r2)-y2*(s2-y2)) == 0
assert simplify((w2+1/w2)**2-s2*(w2+1/w2)
                - (w2**2-s2*w2+2+1/w2**2-s2/w2)) == 0
assert F(48,49)*F(19,3) >= 6
assert F(14)+2+F(1,14) == F(225,14)
assert 1+F(64,7)+F(1,30) < 11 and F(1,2)+F(64,7)+F(1,30) < 10
def square_bound(z2):
    return (z2+1/z2)**2
assert F(97,25)**2 > 15 and square_bound(F(122,25)) < 26
assert F(18,5)**2 > F(37,4)+F(18,5) and square_bound(F(18,5)) < 16
# Check the Frobenius RR scaling on complete intersections using the Koszul sum.
for ell2 in (1,2,3,7):
    for m2 in (1,2,4,8):
        for q3 in (2,3,5,9):
            def line_chi(l2):
                return d0*R(1,6)*l2**3+c0*R(1,12)*l2
            chi2 = (line_chi(a0)-line_chi(a0-ell2*q3)-line_chi(a0-m2*q3)
                    +line_chi(a0-(ell2+m2)*q3))
            assert expand(chi2-d0*ell2*m2*q3**2*(a0-R(q3*(ell2+m2),2))) == 0

# A one-component extension and the weighted intersection identity.
for degree2 in range(-50,51):
    assert 2*(degree2//2)+2-degree2 > 0
    assert -(degree2//2)-1 == ceil(F(-degree2,2))-1
wts = symbols("w1 w2 w3")
gg = symbols("g1 g2 g3")
length_pairs = {(0,1):a0, (0,2):b0, (1,2):c0}
lhs = 2*sum(w**2*g for w,g in zip(wts,gg))
lhs += 2*sum(wts[i]*wts[j]*l for (i,j),l in length_pairs.items())
rhs = 2*(sum(gg)+sum(length_pairs.values()))
for i,w in enumerate(wts):
    rhs += (w**2-1)*(2*gg[i]+sum(l for pair,l in length_pairs.items() if i in pair))
rhs -= sum((wts[i]-wts[j])**2*l for (i,j),l in length_pairs.items())
assert expand(lhs-rhs) == 0
for w in range(2,101):
    assert 2*(w**2-1) <= 3*(w**2-w)

# The genus bound for a line bundle, including the negative part and multiplicity.
A11 = F(37,4)
assert A11+2+1/A11 < F(23,2)
assert 1+4*F(23,2) < 7**2
assert F(1,8192)+F(1,2*8192)+F(1,8192**3) < F(1,4096)
assert F(256,255)*F(3,2) < 2
assert F(1,2048)+F(1,8*90) < F(1,256) and 90**2 < 8192
assert F(1,4)-F(127,128) < -F(1,4)
assert 16**2*60**3 < (8192-32)**2

# Gap modulo twice the projected lattice, sign changes and rounding.
eps3 = F(1,8192)  # Both t/n and d/t for n >= 2^26 d.
assert F(8192,4096**2) == F(1,2048)
assert (1+16*eps3)*4096*eps3 < 1
assert F(256,255)*(1+16*eps3) < F(9,8)
assert F(9,16)**2+13*F(9,16)*eps3+4*eps3**2 < F(1,3)
assert 128*F(9,16)*eps3+4*eps3**2 < 1
assert F(256,255)*(F(9,8)+6*eps3**3) < F(7,6)
assert (F(9,8)+3*F(7,6))*eps3 < F(1,2)
assert 2-F(13*7,6)*eps3-F(49,36) > 6*eps3**2
c3, e3, x3, y3, w3 = symbols("c3 e3 x3 y3 w3")
norm_diff = -x3-y3+2*c3
norm_sum = -x3-y3-2*c3+(2*w3)**2/e3
assert expand(norm_sum-norm_diff-4*(w3**2/e3-c3)) == 0
for d3 in (1,5,14,1024,2048,65537):
    for n3 in (8192,8193,9730,2**26*d3,2**26*d3+1,11**8*d3+2):
        t23 = n3*d3
        q3 = max(12,1+isqrt((n3-1)//(256*d3)))
        b3 = 8*q3*d3
        h3 = (n3-8-q3)*b3
        assert n3-2*q3 >= 8 and 4*b3**2 >= t23
        assert 2*b3 <= isqrt(t23)+192*d3
        gaps = {h3*(i*i+j*j-2)+F((i+j)**2*b3**2,t23)
                for i,j in product(range(-9,10,2),repeat=2)
                if (i,j) not in ((1,-1),(-1,1))}
        assert min(gaps) == min(F(4*b3**2,t23),16*h3)
        assert min(gaps) >= 1
        if n3 >= 2**26*d3:
            assert 2*b3 <= isqrt(t23)+16*d3
            assert min(gaps) == F(4*b3**2,t23)
            for val3 in (-4,0,2*n3//3):
                assert (2*n3*b3-val3+n3)//(2*n3) == b3

# Weighted elementary transforms. Compare the successive changes to the
# formula with signed orders, including an initial negative twist.
t4,m4,h4,c4,l4,a4,b4,k4 = symbols("t4 m4 h4 c4 l4 a4 b4 k4")
def modification_cost(order4):
    return -order4*a4+R(1,2)*order4**2*t4
for low4 in range(-5,6):
    for high4 in range(low4,7):
        incremental4 = modification_cost(low4)
        incremental4 -= sum(a4-(j+R(1,2))*t4 for j in range(low4,high4))
        assert expand(incremental4-modification_cost(high4)) == 0
# Subtract the RR estimate, isolating the contribution of each weight.
delta4 = m4**2*l4-c4-t4
upper4 = (b4-m4*h4)**2*l4/2
lower4 = -m4*l4*h4*a4+h4**2*delta4/2
assert expand(upper4-lower4-(b4**2*l4/2
              -m4*l4*h4*(b4-a4)+(c4+t4)*h4**2/2)) == 0
# Majorization after subtracting ordered vanishing orders.
for beta4 in product(range(-2,3),repeat=3):
    if list(beta4) != sorted(beta4,reverse=True):
        continue
    for hh4 in ((-2,0,2),(-2,-2,-2),(0,0,0),(0,1,3)):
        max4 = tuple(b-h for b,h in zip(beta4,hh4))
        for i4,j4 in product(range(6),repeat=2):
            test4 = (max4[0]-i4,max4[1]+i4-j4,max4[2]+j4)
            if test4[0] >= test4[1] >= test4[2]:
                assert sum(x*x for x in test4) <= sum(x*x for x in max4)
# The squared coefficient in the restriction estimate.
assert 2*8**2 < 12**2
assert 37*F(65,64) < (F(13,2)-F(3,16))**2
# The last quotient in Section 18, including errors in the upper tail.
v4,s4,D4 = symbols("v4 s4 D4")
assert expand(2*(s4**2-2*D4-a4**2)-(s4+a4)**2
              -((s4-a4)**2-4*(D4+a4**2))) == 0
assert expand(s4**2-2*D4-(v4**2+(s4+a4-v4)**2+a4**2)
              -2*((v4-a4)*(s4-v4)-D4-a4**2)) == 0
def ratio4(w4):
    return 4*w4+2+1/(4*w4)
assert ratio4(F(37,4))*F(17,16) < F(13,2)**2
assert ratio4(F(37,4))*F(65,64) < (F(13,2)-F(1,8))**2
assert ratio4(F(43,6))*F(37,36) < (6-F(1,6))**2
assert F(11,8) < 2 and F(41,4) < 2*F(13,2)
assert 2**3 < 4**2 and F(17,4) < 4*F(11,2)
# Leading coefficient of the section count on a fixed flag.
for n4 in range(0,90):
    assert sum((i4+1)*(n4-i4) for i4 in range(n4+1)) == comb(n4+2,3)

# Primitive determinants, the surface twist and the rank/degree partitions.
l5,b5,d5,g5,h5,n5,z5 = symbols("l5 b5 d5 g5 h5 n5 z5")
def baseline5(b5):
    return b5*b5/(2*d5)+b5/2
shift5 = (l5-R(1,2))*d5-b5
assert simplify(g5-l5*b5+(l5**3-(l5-1)**3)*d5/6
                -(g5-baseline5(b5)+(R(1,24)+shift5**2/(2*d5**2))*d5)) == 0
assert simplify((n5-1)**2*h5*(h5+1)+(h5+1)-n5**2*h5
                - ((n5-1)*h5-1)**2) == 0
assert simplify(centered_chern(h5,1,-z5,g5)[1]-g5-z5/h5-1/(3*h5**2)) == 0
assert 288**2 < 44**3 and 6**2 > 2**5 and F(3,2)*F(13,2) < 10
for n5 in range(1,10):
    for h5 in range(1,9):
        bound5 = F(1,h5+1) if n5 == 1 else (n5-1)**2+F(1,h5)
        for count5 in range(1,min(n5,h5+1)+1):
            for mm5 in weak_compositions(n5-count5,count5):
                ms5 = [x+1 for x in mm5]
                for rr5 in weak_compositions(h5+1-count5,count5):
                    rs5 = [x+1 for x in rr5]
                    sum5 = sum(F(x*x,r) for x,r in zip(ms5,rs5))
                    assert sum5 <= bound5
                    if ((n5 >= 4 and sum5 > n5*(n5-2))
                        or (n5 == 3 and sum5 >= 5)):
                        assert count5 == 2 and (n5-1,1) in zip(ms5,rs5)
# The residual estimates at the lower endpoint and each change of M.
for M5 in range(19,500):
    low5 = max(F(60),F(M5*(M5-2),6))
    assert low5/M5 >= 3
    assert max(F(7,2)-low5/4,M5+F(3,2)-(M5-1)*low5/(2*M5)) <= -7
assert min((t-1)*(60-t) for t in (3,17)) == 114
assert 96-6*(7+20//2) < -F(1,6)
assert 96+4*(6-32) == -8

# Seshadri constants and the number of conditions on primitive sections.
for mul6 in range(2,500):
    j6 = isqrt(mul6)
    length6 = j6*mul6-comb(j6+2,3)
    assert length6 >= 0 and 9*length6**2 >= mul6**3
assert 36*26 < 10**3 and 4**3*12 < 10**3
assert F(5,6)**3+F(12,6**3) < 1
assert 26*8 < 15**2
assert F(7,64)+F(36,256) == F(1,4)
assert 9*(1+F(51,10))**2 <= 7**3 and F(51,10)**2 > 26
assert F(1,16)+F(7,100) < F(1,4) and 100**3 < 2**20
assert 20*6 < 2**20
assert comb(2**14+1,2) <= 2**31//8
assert (2**14-3) > 168*97 and 26*27 < 27**2
assert F(1,7)+F(27,169) < F(1,3)
assert 2**26 > 64*12*12800
# The two-step filtration for a smooth divisor of class 2H.
rank6,u6,m6,d6 = symbols("rank6 u6 m6 d6")
ch26 = d6*(m6**2/(2*rank6)-u6)
assert simplify(centered_chern(rank6,m6,ch26/d6,b5)[1]-b5
                +m6**3/(6*rank6**2)-m6*u6/rank6) == 0
assert F(1,8)+F(1,2*1000)+F(1,128) < F(9,64)
assert 6*F(3,8)**3+F(1,96)+F(1,1000) < F(33,100) < F(1,3)-F(1,2**37)
assert F(1,2)+F(1,1000) < F(9,10)
assert F(4,2**36)+F(3*18*16**4*12800**3,2**78) < F(1,4096)
assert F(26,2048) < F(1,64) and F(26,2**35) < F(1,128**2)
assert 7+F(1,3*2**78)+F(11,4*2**17) < F(11,4)**2
assert (F(11,4)+F(4,11))**2 < 10
assert F(3,2)*(F(11,4)+F(4,11))*F(1,2**17)+F(1,2**36) < F(1,128)
# Independent rounding on three components, including the off-diagonal terms.
for coeff6 in ((1,1,2),(1,4,17),(4,4,4),(83,22,7)):
    deg6 = (1,2,5)
    alpha6 = F(sum(deg6),sum(x*y for x,y in zip(deg6,coeff6)))
    vals6 = [alpha6*x for x in coeff6]
    lows6 = [int(x) for x in vals6]
    prob6 = [x-y for x,y in zip(vals6,lows6)]
    def square6(xs6):
        return -sum(2*(1+b)*x*x for b,x in zip(deg6,xs6))+2*(xs6[0]+xs6[2])*xs6[1]
    average6 = F(0)
    for flags6 in product((0,1),repeat=3):
        xs6 = [a+b for a,b in zip(lows6,flags6)]
        assert sum(b*x for b,x in zip(deg6,xs6)) <= 2*sum(deg6)
        weight6 = F(1)
        for bit6,pr6 in zip(flags6,prob6):
            weight6 *= pr6 if bit6 else 1-pr6
        average6 += weight6*square6(xs6)
    assert average6 == square6(vals6)-sum(2*(1+b)*p*(1-p) for b,p in zip(deg6,prob6))

# Multiplier ideals and the failure of separation on a generically lci curve.
C7 = F(183,20)
assert 7+F(1,24000)+2+F(1,7) < C7
def ratio7(y7):
    return y7*y7/(y7+C7)
def table7(k7):
    return {1:F(3,19),2:F(1,4),4:F(1,4)}.get(k7,F(1,3))
for k7 in range(1,5):
    costs7 = [sum(comb(ceil((x+2)/table7(k7))+2,3) for x in row7 if x)
              for row7 in weak_compositions(k7,k7)]
    assert max(costs7) == (1330,816,680,2600)[k7-1]
    a7 = isqrt(k7)
    assert max(costs7)+2 <= F((3*a7*a7-3*a7+1)*8000,6)
x7 = symbols("x7")
assert expand(8*(3*x7**2-3*x7+1)-7*(x7**2+2*x7)-(x7-2)*(17*x7-4)) == 0
assert 6*1000*8 < 7*8000
assert 10*9**3 < 8000 and ratio7(F(9,20)) > F(63,8000)
for k7 in range(1,6):
    assert ratio7(F(63*k7,128)) > (isqrt(k7)*table7(k7))**2
assert ratio7(F(63*6,128)) > F(6,9)
assert F(225*8,14) == F(900,7)
assert 49**3*32 < 2**22 and F(49,16) > 3
assert expand(32*(3*x7**2-3*x7+1)-6*(x7**2+2*x7)
              - (90*(x7-1)**2+72*(x7-1)+14)) == 0
assert F(1,16)/(F(1,4)+12) > F(1,256) and F(37,4)+2+F(1,7) < 12

# Low-degree sections, including the change of the flag weight for rank three.
assert max(comb(30,3),2*comb(23,3)) == 4060
assert 6*4062 < 25000
assert ratio7(F(15,32)) > F(1,49) and ratio7(F(1,6)) > F(31,25000)
assert 900*2**3 < 7*8000
for l8 in range(1,4):
    weights8 = [-F(1,3)]*(3-l8)+[F(1,l8)-F(1,3)]*l8
    assert sum(weights8) == 0 and max(weights8)-min(weights8) <= 1
    assert sum(x8*x8 for x8 in weights8) == F(1,l8)-F(1,3) <= F(2,3)
b8,d8 = symbols("b8 d8",positive=True)
for k8 in (1,2):
    small8 = (F(25,4)*b8**3+b8**2/4 if k8 == 1
              else F(49,6)*b8**3-5*b8**2/6)
    lci8 = (F(9,2) if k8 == 1 else F(16,3))*b8**3+b8**2
    a8 = 2-1/b8
    assert simplify(a8*b8**2+((k8+1)*a8+2+(1+1/b8)/(2*(k8+1)))*b8**3
                    - small8+b8) == 0
    assert simplify(b8**2+(k8+3+F(1,k8+1))*b8**3-lci8) == 0
    assert min(F(25,4),F(49-5,6)) > F(4,k8)
    assert 2*(k8+1) < k8*(k8+3+F(1,k8+1))
    w08 = F(2*(k8+1),3)
    D08 = 16*w08+8+1/w08
    assert D08 == (F(361,12) if k8 == 1 else F(81,2))
    assert F(64,3*k8)/D08 == (F(256,361) if k8 == 1 else F(64,243))
    w8 = w08+4/(3*k8*d8)
    assert simplify(4*ratio4(w8)-D08-64/(3*k8*d8) - (1/w8-1/w08)) == 0

# Period weights for neighbouring sublattices in the maximum principle.
a9,b9,A9 = symbols("a9 b9 A9",positive=True)
u9,v9 = symbols("u9 v9")
def directional9(expr):
    return u9*diff(expr,a9)+v9*diff(expr,b9)
z9 = a9*b9/(a9+A9*b9)
x9 = b9-z9
assert simplify(directional9(directional9(z9))
                +2*A9*(b9*u9-a9*v9)**2/(a9+A9*b9)**3) == 0
assert simplify(diff(z9,a9)-x9/(a9+A9*b9)) == 0
assert simplify(diff(z9,b9)-a9**2/(a9+A9*b9)**2) == 0
assert simplify(a9*x9/A9-z9**2-a9*A9*b9**3/(a9+A9*b9)**2) == 0
assert simplify(2*x9/b9-diff(x9,b9)-A9**2*b9**2/(a9+A9*b9)**2) == 0
def ranks9(g9):
    return [k9 for k9 in range(1,g9+1) if comb(max(0,g9-1-2*k9)+1,2) >= k9]
assert [ranks9(g9) for g9 in range(2,8)] == [[],[],[1],[1],[1],[1,2]]

# The optimal elementary bounds used in the two-minima interpolation.
T9,Y9,p9,K9 = symbols("T9 Y9 p9 K9",nonnegative=True)
assert expand(F(25,32)-(5*T9-8*T9**2)-8*(T9-F(5,16))**2) == 0
assert expand(5*(1-Y9+Y9**2/2)-(1+Y9/2)**2-(3*Y9-4)**2/4) == 0
assert simplify(p9*(1-Y9+Y9**2/2-(2-K9*p9)*(1+Y9/2)**2)
                +p9+3*p9*Y9-K9*p9**2*Y9**2/4-K9*p9**2*(1+Y9)) == 0
assert F(25,14) < F(5,2) and F(2,5) < F(14,25) and F(16,3) < 9

# The leading coefficient in the time integral and the two-dimensional limit.
d10,x10 = symbols("d10 x10",positive=True)
assert simplify(2*x10**2+40/d10-(2-d10/2)*(x10+2)**2
                -(d10*x10-8+2*d10)**2/(2*d10)-8/d10-8) == 0
assert simplify(2-d10/2-(2-d10)*(1+d10/25)
                -d10*(21+2*d10)/50) == 0
assert F(1,2*(1+2+1)) == F(1,8)

# Exterior differential of invariant two-forms, short classes, Section 15.
# Order the pairs as xy, xz, xw, yz, yw, zw. Structure constants
# [x,y] = a z + b w, [x,z] = f w include Heisenberg times a line at b=f=0.
a11,b11,f11 = symbols("a11 b11 f11")
def nil_d2(a,b,f):
    bracket = {(0,1,2):a, (0,1,3):b, (0,2,3):f}
    def wedge(i,j,u,v):
        return int((i,j) == (u,v)) - int((j,i) == (u,v))
    def row(i,j,k):
        return [sum(sign*bracket.get((p,q,t),0)*wedge(t,r,u,v)
                    for sign,p,q,r in [(-1,i,j,k),(1,i,k,j),(-1,j,k,i)]
                    for t in range(4)) for u,v in combinations(range(4),2)]
    return [row(i,j,k) for i,j,k in combinations(range(4),3)]
assert nil_d2(a11,b11,f11) == [
    [0,0,0,0,-f11,b11], [0,0,0,0,0,-a11], [0]*6, [0]*6]
aL,bL,zL,wL = symbols("aL bL zL wL",positive=True)
assert simplify(aL*bL*zL*wL/(aL*bL) - zL*wL) == 0
assert simplify(aL*bL*zL*wL/(wL/(f11*zL))/wL - f11*aL*bL*zL**2/wL) == 0

# Five-dimensional hypersurfaces and flux identities, Sections 16 and 17.
# Use one-based indices and sparse exterior powers.
def exterior_product(*forms):
    result = {():1}
    for form in forms:
        temp = {}
        for i,x in result.items():
            for j,y in form.items():
                if set(i).intersection(j):
                    continue
                k = tuple(sorted(i+j))
                sign = (-1)**sum(a>b for a in i for b in j)
                temp[k] = temp.get(k,0)+sign*x*y
        result = {k:expand(v) for k,v in temp.items() if expand(v) != 0}
    return result

def exterior_sum(*forms):
    out = {}
    for form in forms:
        for i,v in form.items():
            out[i] = out.get(i,0)+v
    return {i:expand(v) for i,v in out.items() if expand(v) != 0}

def contraction(i,form):
    return {tuple(x for x in k if x!=i): (-1)**k.index(i)*v
            for k,v in form.items() if i in k}

def exterior_diff(derivatives,form):
    return exterior_sum(*(exterior_product(d,contraction(i,form))
                          for i,d in derivatives.items()))

p11,q11 = symbols("p11 q11")
hypo = {4:{(1,2):a11}, 5:{(1,4):f11,(1,2):b11,(1,3):p11,(2,3):q11}}
assert all(not exterior_diff(hypo,d) for d in hypo.values())
om11 = {(i,j):symbols(f"s{i}{j}") for i,j in combinations(range(1,6),2)}
dom11 = exterior_diff(hypo,om11)
# The centre pairs trivially with the commutator. Two more components vanish.
assert dom11[1,2,4].subs(om11[4,5],0) == f11*om11[2,5]
assert dom11[1,3,4].subs(om11[4,5],0) == f11*om11[3,5]
assert dom11[1,2,3].subs({om11[2,5]:0,om11[3,5]:0}) == -a11*om11[3,4]-q11*om11[1,5]
# Fix a unit real gradient, allowing all phases of the complex volume form.
co11,si11 = symbols("co11 si11",real=True)
phi11 = {(1,3,5):co11,(1,4,6):-co11,(2,3,6):-co11,(2,4,5):-co11,
         (1,3,6):-si11,(1,4,5):-si11,(2,3,5):-si11,(2,4,6):si11}
kap11 = {(1,2):1,(3,4):1,(5,6):1}
phi_im11 = {k:v.subs({co11:si11,si11:-co11},simultaneous=True) for k,v in phi11.items()}
rho11 = contraction(2,phi11)
assert not exterior_sum(exterior_product({(2,):1},phi11),
                        exterior_product({(1,):1},phi_im11))
assert exterior_product({(2,):1},kap11,kap11) == {(2,3,4,5,6):2}
assert exterior_product(phi11,rho11) == {(2,3,4,5,6):2*co11**2+2*si11**2}
assert exterior_sum(exterior_product({(2,):1},rho11),
                    exterior_product({(1,):1},contraction(1,phi11))) == phi11

# The partial trace and the exponential integral in Section 18.
p12 = F(499,1000)
assert (1+p12)/(12*p12) < F(51,100)**2
upper12 = F(289,1000)
assert upper12**2 > F(1,12)
assert (F(17,50)-upper12)**2 > (F(1,2)-p12)/p12
assert (F(1,12)+F(17,50)**2)/F(49,100) < F(1,2)
assert 2*p12*(1-upper12)**2 > F(1,2)
assert 5+F(80,9)*6 < 59
# exp(x) <= 1/(1-x) on [0,1), rho <= 1/20.
assert F(59,64)/(1-F(1,64*20)) < F(15,16)
assert F(1,64)/4 == F(1,256)

# Horizontal three-planes in Section 20, in a non-orthonormal frame.
from sympy import I, Matrix
a13,b13,c13,x13,y13,z13,p13,q13,r13 = symbols("a13 b13 c13 x13 y13 z13 p13 q13 r13")
G13 = Matrix([[a13,z13,y13],[z13,b13,x13],[y13,x13,c13]])
K13 = Matrix([[0,r13,-q13],[-r13,0,p13],[q13,-p13,0]])
P13 = Matrix([p13,q13,r13])
assert expand((G13+I*K13).det()-G13.det()+(P13.T*G13*P13)[0]) == 0

# Unit complex volume form, horizontal restrictions, and period factors,
# Sections 21 and 23. The real coframe is e1, Je1, e2, Je2, e3, Je3.
theta14 = exterior_product(*({(i,):1,(i+1,):I} for i in [1,3,5]))
assert len(theta14) == 8 and all(abs(v)==1 for v in theta14.values())
assert contraction(3,contraction(1,theta14)) == {(5,):1,(6,):I}
a14,b14,c14,d14,p14,q14 = symbols("a14 b14 c14 d14 p14 q14")
two14 = {(1,2):a14,(1,3):b14,(1,4):c14,(2,3):d14,(2,4):p14,(3,4):q14}
star14 = {(3,4):a14,(2,4):-b14,(2,3):c14,(1,4):d14,(1,3):-p14,(1,2):q14}
assert exterior_product(two14,two14) == exterior_product(star14,star14)
D14,r14,V14,m14 = symbols("D14 r14 V14 m14",positive=True)
assert simplify(D14**6*(1/(6*D14**6))/8)==R(1,48)
assert simplify((V14*m14/r14**6)**2/(8*V14/r14**6)
                - V14*m14**2/(8*r14**6))==0

# Measures at adjacent radii and the degree factor in Sections 26 and 27.
# Formal leading coefficients only. q and l are real dimensions.
dens15,prod15,vt15,al15,rad15,mag15 = symbols(
    "dens15 prod15 vt15 al15 rad15 mag15", positive=True)
for q15 in range(2,6):
    for l15 in range(1,7-q15):
        next15 = prod15*vt15*rad15**l15
        mass15 = dens15*al15*rad15**(q15+l15)/next15
        assert simplify(mass15*mag15**q15*vt15/al15
                        - dens15*(mag15*rad15)**q15/prod15)==0
        for p15 in (3,4):
            b15 = p15-q15
            if 0 <= b15 <= l15:
                assert simplify(mass15*vt15/(al15*rad15**p15)
                                - dens15/(prod15*rad15**b15))==0
assert contraction(3,contraction(1,exterior_product(kap11,kap11))) == {(2,4):-2}
assert simplify(6*D14**4*D14**2*(1/(6*D14**6)))==1
h15,H15,u15,U15 = symbols("h15 H15 u15 U15",positive=True)
assert simplify((D14**3*h15*H15)**6/(D14**6*h15*H15*u15*U15)**3
                - (h15*H15/(u15*U15))**3)==0

# Symplectic averaging in Section 30. Express the symplectic plane as
# the graph of a real map from <e3,Je3> to <Je1,Je2>, without normalizing it.
a16,b16,c16,d16,u16,v16 = symbols("a16 b16 c16 d16 u16 v16")
s16 = Matrix([0,a16,0,b16,1,0])
t16 = Matrix([0,c16,0,d16,0,1])
J16 = Matrix(6,6,lambda i,j:kap11.get((j+1,i+1),0)-kap11.get((i+1,j+1),0))
assert t16.dot(J16*s16)==1
xi16 = u16*s16+v16*t16
beta16 = -xi16.dot(s16)*J16*t16+xi16.dot(t16)*J16*s16
assert expand((beta16-xi16).dot(s16))==expand((beta16-xi16).dot(t16))==0
# beta16 is the corrected covector, xi16-beta16 is the horizontal correction.
corrected16 = {(j+1,):entry for j,entry in enumerate(beta16)}
three16 = exterior_product(corrected16,kap11)
def contract16(x,form):
    return exterior_sum(*({k:a*v for k,v in contraction(j+1,form).items()}
                          for j,a in enumerate(x)))
assert not contract16(t16,contract16(s16,three16))

# Diameter exponents and the two parts of the sum over radii, Sections 32–34.
r17,u17,s17,v17,t17 = symbols("r17 u17 s17 v17 t17", positive=True)
for mass17,cost17 in ((t17**3/r17,r17*t17),(t17**4/(r17*u17),r17*u17)):
    assert simplify(t17**4/mass17-cost17)==0
prod17 = r17*u17*s17*v17
d17 = D14**12*(r17*u17)**3
assert simplify(prod17/s17**2-r17*u17*v17/s17)==0
assert simplify(D14**12*(prod17/s17**2)**3/d17-(v17/s17)**3)==0

# The Euler class relation, area and scale exponents, Sections 35–38.
E1812,E1813,E1823,x18,y18,z18 = symbols("E1812 E1813 E1823 x18 y18 z18")
Euler18 = {(1,2):E1812,(1,3):E1813,(2,3):E1823}
sigma18 = {(1,):x18,(2,):y18,(3,):z18}
assert exterior_product(sigma18,Euler18) == {(1,2,3):x18*E1823-y18*E1813+z18*E1812}
# On a symplectic two-plane the corrected vector is -Jw4/kappa(w3,w4).
w18 = Matrix([0,x18,0,y18,u16,v16])
beta18 = -J16*w18
assert beta18.dot(w18) == 0
assert expand(beta18[4]*w18[5]-beta18[5]*w18[4]) == u16**2+v16**2
assert simplify(t17**4/(t17**5/(r17*u17*s17))-r17*u17*s17/t17)==0
assert simplify((prod17/s17)*(1/v17)-r17*u17)==0
assert simplify((r17**2*u17)**2*u17/r17-(r17*u17)**3)==0
assert simplify(D14**2*(r17*u17)**F(3,2)-d17**F(1,2)/D14**4)==0

# Hodge-star identities on four- and five-planes, Section 43.
def hodge_star19(n,form):
    out = {}
    for k,v in form.items():
        complement = tuple(j for j in range(1,n+1) if j not in k)
        out[complement] = (-1)**sum(i>j for i in k for j in complement)*v
    return out
z19,t19,b19 = symbols("z19 t19 b19")
kap19 = {(1,2):1,(3,4):z19}
L19 = hodge_star19(4,kap19)
S19 = hodge_star19(4,{(1,2,3,4):z19})
A19 = hodge_star19(4,{(1,3,4):b19})
B19 = hodge_star19(4,{(2,3,4):b19})
beta19 = exterior_sum(exterior_product(A19,B19),exterior_product(S19,L19))
assert {k:v.subs(b19**2,1-z19**2) for k,v in beta19.items()} == kap19
assert exterior_product(kap19,L19) == {(1,2,3,4):1+z19**2}
S19 = hodge_star19(5,{(1,2,3,4):t19})
A19 = hodge_star19(5,{(1,3,5):t19,(2,4,5):-t19})
B19 = hodge_star19(5,{(1,4,5):t19,(2,3,5):t19})
assert not exterior_product(S19,A19,B19)
for form19 in (A19,B19):
    assert exterior_product(S19,form19,form19) == {(1,2,3,4,5):2*t19**3}

# Averaging a rank-one perturbation of the derivative in Section 47.
# Each minor of I+t*u*v^T is affine in t. Its symmetric average is unchanged.
h20 = symbols("h20")
u20,v20 = Matrix(symbols("u20:25")),Matrix(symbols("v20:25"))
id20 = Matrix.eye(5)
perturbed20 = id20+h20*(u20*v20.T)
for k20 in range(1,4):
    for rows20,cols20 in product(combinations(range(5),k20),repeat=2):
        minor20 = expand(perturbed20.extract(rows20,cols20).det())
        assert expand(minor20+minor20.subs(h20,-h20))==2*id20.extract(rows20,cols20).det()

# Common radii, Section 48. The 30 and 21 terms here include their conjugates.
assert expand((1-h20**2)/2 + h20**2/4 + (2+h20**2)/4) == 1
w20,R20,V20,p20,q20,r20 = symbols("w20 R20 V20 p20 q20 r20",positive=True)
scaled20 = V20*(R20/r20)**6
s20 = scaled20*p20/(w20*R20**3)
period2_20 = V20*p20**2/(8*w20**2*r20**6)
assert simplify(s20**2/(8*scaled20)-period2_20)==0
mass20 = q20/R20**3
inv20 = 1/(mass20**2*(2+(p20/q20)**2))
assert simplify(inv20*p20**2/R20**6 - p20**2/(2*q20**2+p20**2))==0
assert simplify(V20/(4*w20**2*(r20/R20)**6)*p20**2/R20**6 - 2*period2_20)==0

# Signs in the descent to the nerve, Section 52. Models of the weighted
# Hodge-star relation and the three self-dual two-forms, Sections 53–54.
sign21 = 1
for j21 in range(1,6):
    sign21 *= (-1)**j21
    assert sign21 == (-1)**(j21*(j21+1)//2)
gamma21 = {(1,2):1,(3,4):1}
L21 = hodge_star19(5,{k:t19*v for k,v in gamma21.items()})
assert exterior_product(S19,gamma21) == L21
assert exterior_product(A19,A19)=={k:2*t19*w for k,w in hodge_star19(5,S19).items()}
for two21 in (gamma21,A19,B19):
    assert hodge_star19(4,two21)==two21
assert not exterior_product(A19,gamma21)
assert not exterior_product(B19,gamma21)
assert exterior_product(gamma21,L21)=={(1,2,3,4,5):2*t19}

# Restriction to two vertical arguments, Sections 58 and 59.
kk22 = {k:R(v,2) for k,v in exterior_product(kap11,kap11).items()}
a22,b22,c22,d22,p22,q22,u22,v22 = symbols("a22 b22 c22 d22 p22 q22 u22 v22")
x22 = Matrix([0,a22,0,b22,p22,q22])
y22 = Matrix([0,c22,0,d22,u22,v22])
h22 = contraction(3,contraction(1,kk22))
assert contract16(y22,contract16(x22,h22))=={():-a22*d22+b22*c22}
assert contract16(x22,contraction(3,contraction(1,theta14)))=={():p22+I*q22}
assert simplify((s17*v17)**2/prod17 - (s17/u17)*(v17/r17))==0
assert simplify(prod17/r17**4-(u17/r17)*(s17/r17)*(v17/r17))==0
assert simplify(prod17/u17**3-r17*(s17/u17)*(v17/u17))==0

# The curvature formula from angular lifts, Section 61.
# Three functions summing to 1 and an antisymmetric family g_ab.
p23,q23 = symbols("p23 q23")
b23 = [p23,q23,1-p23-q23]
db23 = [{(1,):1},{(2,):1},{(1,):-1,(2,):-1}]
g23 = {(j,k):symbols(f"g23_{j}{k}") for j,k in combinations(range(3),2)}
g23.update({(k,j):-x for (j,k),x in list(g23.items())})
g23.update({(j,j):0 for j in range(3)})
def curv23(j,k,l):
    return g23[j,k]+g23[k,l]+g23[l,j]
for j,k in product(range(3),repeat=2):
    for p in range(2):
        assert expand(sum((g23[k,l]-g23[j,l]-curv23(j,k,l))
                          *db23[l].get((p+1,),0) for l in range(3)))==0
K23 = exterior_sum(*(exterior_product({():b23[k]*curv23(j,k,l)},db23[j],db23[l])
                     for j,k,l in product(range(3),repeat=3)))
assert expand(K23[1,2] + 2*curv23(0,1,2)) == 0

# Totally real normal form and the imaginary part in (Section 62).
# H has columns e1,e2,te3+uJe1; Jb is corrected to its vertical projection.
t23,u23,x23,y23,z23 = symbols("t23 u23 x23 y23 z23", real=True)
H23 = Matrix.hstack(Matrix.eye(6)[:,0],Matrix.eye(6)[:,2],
                   Matrix([0,u23,0,0,t23,0]))
w23 = J16*H23*Matrix([x23,y23,z23])-H23*Matrix([-u23*z23,0,u23*x23])
assert all(simplify(e.subs(t23**2,1-u23**2))==0
           for e in (H23.T*w23).applyfunc(expand))
im23 = {k:v.as_real_imag()[1] if hasattr(v,"as_real_imag") else 0
        for k,v in theta14.items()}
pair23 = [contract16(H23[:,(j+2)%3],contract16(H23[:,(j+1)%3],
                       contract16(w23,im23)))[()] for j in range(3)]
assert pair23 == [t23*x23,t23*y23,t23*z23]

# Sections 64 and 67. Restriction of the four-form after the horizontal
# correction and the imaginary period from the kernel on a surface.
h24 = [H23[:,j] for j in range(3)]
b24 = H23*Matrix([x23,y23,z23])
f24,g24,l24 = symbols("f24 g24 l24",real=True)
bp24 = H23*Matrix([f24,g24,l24])
def eval24(form,*vs):
    for v in vs:
        form = contract16(v,form)
    return form.get((),0)
def eq24(x):
    return expand(expand(x).subs(t23**2,1-u23**2))==0
assert eq24(eval24(kk22,J16*b24,*h24)+
            sum(Matrix([x23,y23,z23])[j]*eval24(kap11,h24[(j+1)%3],h24[(j+2)%3])
                for j in range(3)))
for j,k in combinations(range(3),2):
    assert eq24(eval24(kk22,J16*b24,J16*bp24,h24[j],h24[k])
                -eval24(kap11,b24,bp24)*eval24(kap11,h24[j],h24[k])
                +b24.dot(h24[j])*bp24.dot(h24[k])-b24.dot(h24[k])*bp24.dot(h24[j]))
w24 = Matrix([0,c22,0,d22,0,0])
tmp24 = {(j+1,):eval24(theta14,x22,w24,h24[j]) for j in range(2)}
for j,t in enumerate([c22,d22]):
    assert expand(hodge_star19(2,tmp24)[j+1,]+I*(p22+I*q22)*t)==0

# Section 68. Integrating the radial bound for a variable log-density.
from sympy import Function
x25 = symbols("x25",positive=True)
F25 = Function("F25")(x25)
f25 = diff(F25,x25)
int25 = x25**2*diff(f25,x25)-2*x25*f25+2*F25
assert simplify(diff(int25,x25)-x25**2*diff(f25,x25,2))==0
assert simplify(diff(f25,x25)-int25/x25**2-2*diff(F25/x25,x25))==0

# Sections 73, 75 and 76. The three directions for the trace, the
# relative phase, and the estimate in terms of successive scale ratios.
from sympy import sqrt as sym_sqrt
directions26 = [Matrix([1,0]),Matrix([1,sym_sqrt(3)])/2,
                Matrix([-1,sym_sqrt(3)])/2]
assert sum((2*d*d.T/3 for d in directions26),Matrix.zeros(2))==Matrix.eye(2)
w26 = Matrix([0,0,0,0,p22,q22])
e26,f26 = h24[:2]
assert expand(eval24(theta14,f26,w26,w24)
              -I*c22*eval24(theta14,e26,f26,w26))==0
r26,A26,B26,C26 = symbols("r26 A26 B26 C26",positive=True)
u26,s26,v26 = r26*A26,r26*A26*B26,r26*A26*B26*C26
V26 = r26*u26*s26*v26
assert simplify(V26/r26**4-A26**3*B26**2*C26)==0
assert simplify(V26/(r26*u26)**2-A26*B26**2*C26)==0

# Sections 77-81. Contraction of the two real three-forms, the
# divergence correction and the three-dimensional subspace test in C^2.
e27 = [Matrix.eye(6)[:,j] for j in range(6)]
re27 = {k:v.as_real_imag()[0] for k,v in theta14.items()}
im27 = {k:v.as_real_imag()[1] for k,v in theta14.items()}
for x,y in combinations(e27,2):
    Cr = Matrix([eval24(re27,x,y,z) for z in e27])
    Ci = Matrix([eval24(im27,x,y,z) for z in e27])
    assert J16*Cr==Ci
    for z in e27:
        assert eval24(theta14,z,y,x)+eval24(theta14,x,y,z)==0
a27,b27,c27,d27,p27,q27,r27,s27 = symbols(
                      "a27 b27 c27 d27 p27 q27 r27 s27", real=True)
v27 = Matrix([0,0,a27,b27,c27,d27])
w27 = Matrix([0,0,p27,q27,r27,s27])
R27 = eval24(re27,e27[0],v27,w27)
I27 = eval24(im27,e27[0],v27,w27)
K27 = eval24(kap11,v27,w27)
assert expand(R27**2+I27**2+K27**2-v27.dot(v27)*w27.dot(w27)+v27.dot(w27)**2)==0
assert expand(eval24(kk22,e27[0],v27,w27,e27[1])-K27)==0
psi27 = exterior_sum(exterior_product({():a27},contract16(e27[0],re27)),
                     exterior_product({():b27},contract16(e27[0],im27)))
assert expand(exterior_product(psi27,psi27)[3,4,5,6]-2*(a27**2+b27**2))==0
# With V=P_5, each gap h_j/h_{j+1} contributes nonnegatively
# to (P_q)^5/V^q, strictly positively at j=q.
for q in (2,3):
    for j in range(1,5):
        assert 5*min(j,q)-q*j>0

# Sections 82-85. A=span(e2,K Je2+U e3) and the complementary plane C.
# On A, det of v -> Theta(e1,v,Jz') is K times |z'|^2, z' in C.
K28,U28,x28,y28 = symbols("K28 U28 x28 y28",real=True)
a28,b28 = e27[2],K28*e27[3]+U28*e27[4]
c28,d28 = -U28*e27[3]+K28*e27[4],e27[5]
z28 = J16*(x28*c28+y28*d28)
def circle28(v,form):
    return eval24(form,e27[0],v,z28)
det28 = circle28(a28,re27)*circle28(b28,im27)-circle28(b28,re27)*circle28(a28,im27)
assert expand(expand(det28).subs(U28**2,1-K28**2)-K28*(x28**2+y28**2))==0
for pair in [(a28,b28),(c28,d28)]:
    assert expand(eval24(kap11,*pair)-K28)==0
# The harmonic projection estimate in the two choices of Sec. 84.
r28,u28,s28,t28,v28,L28,M28 = symbols("r28 u28 s28 t28 v28 L28 M28",positive=True)
V28 = r28*u28*s28*t28*v28
assert simplify(V28*(L28*t28**2/(r28*u28*t28**3))**2
               -L28**2*s28*v28/(r28*u28*t28))==0
P28 = r28*u28*s28
assert simplify((r28*s28*M28)**2*u28/(r28*s28)-P28*M28**2)==0
# Equalities in the estimate with just the shorter pair (Sec. 86).
assert simplify((u28*s28)**3/P28**2-u28*s28/r28**2)==0
assert simplify((r28*s28*M28)**2*u28/s28-r28*P28*M28**2)==0
assert simplify((P28/r28**2)/(P28**3*M28**4)-(r28*P28*M28**2)**(-2))==0

# Inner products of the averaging kernels in Sec. 83, h=q-2.
# Sum all dyadic (t,s) with t<=s and s >= distance, dropping fixed constants.
for h29 in range(1,4):
    for depth29 in (0,5,16):
        for j29 in range(depth29+1):
            total29 = sum(2**(a29*(h29+1)-b29)
                          for a29 in range(j29+1) for b29 in range(a29,depth29+1))
            assert 2**(h29*j29) <= total29 <= 4*2**(h29*j29)

# Boundary manuscript, Sec. 10. Restrictions for the two fillings of Altmann's Q6.
# Each overlap has coordinates (torus 1, torus 2, circle around -a_j).
# A segment with vector (x,y) contributes the character (-y,x)
# to its torus. Its circle coefficient can be eliminated using the base.
for blocks30,expected30 in [([(1,0),(0,1),(1,1)],(1,2)),([None,None],(2,1))]:
    k30 = len(blocks30)
    n30 = sum(2 if v30 else 3 for v30 in blocks30)
    seg30 = sum(v30 is not None for v30 in blocks30)
    h1res30 = Matrix.zeros(3*k30,2+k30+seg30)
    h2res30 = Matrix.zeros(3*k30,1+2*k30)
    t30 = 2+k30
    for j30,edge30 in enumerate(blocks30):
        base30 = 3*j30
        h1res30[base30,0] = h1res30[base30+1,1] = h1res30[base30+2,2+j30] = 1
        if edge30:
            h1res30[base30,t30],h1res30[base30+1,t30] = -edge30[1],edge30[0]
            t30 += 1
        h2res30[base30,0] = h2res30[base30+1,1+2*j30] = h2res30[base30+2,2+2*j30] = 1
    assert h1res30.rank()==h1res30.cols and h2res30.rank()==h2res30.cols
    assert (3*k30-h1res30.rank(),3*k30-h2res30.rank())==expected30
    assert expected30==(n30-k30-2,k30-1) and sum(expected30)==n30-3==3

# Secs. 12-14 in the boundary manuscript. Let k_X = dim(K_M intersect K_F).
# Before using b2(X)=1, check the dimension of the fiber product and connecting image.
l31,km31,kf31,kx31,wm31,wf31,beta31 = symbols("l31 km31 kf31 kx31 wm31 wf31 beta31")
im31,iff31 = l31-km31,l31-kf31
s31 = l31-(km31+kf31-kx31)
kernel31 = wm31+im31+wf31+iff31-(l31-kx31)
assert expand(kernel31-(wm31+wf31+s31))==0
n31 = (kernel31+s31)/2-1
assert expand(wm31/2-1+s31+beta31-n31-(beta31-wf31/2))==0
# For b2(X)=1 and isolated singularities one has k_X=0 and k_F=b2(F).
chi31 = wm31/2-2+im31+beta31
q31 = (chi31-(n31-1)).subs(kx31,0)
assert expand(q31-kf31-(beta31-wf31/2))==0

# Secs. 15-20 in the boundary manuscript. For a collection of singularities,
# sum tau, c, q, beta and b2, keeping a single notation for the sums.
tau32,c32,rank32 = symbols("tau32 c32 rank32")
q32 = tau32-c32
beta32 = wf31/2+q32-kf31
J32 = tau32-beta32-kf31
assert expand(c32-J32-wf31/2)==0
r32 = n31+q32-rank32
s32 = tau32-rank32
assert expand(r32+c32-s32-n31)==0
assert expand(r32+J32-s32-(n31-wf31/2))==0
# The two analytic sections at the end of Sec. 20.
t32 = symbols("t32")
assert F(3,2)<2 and F(10,3)<4
assert expand((t32**3)**2-(t32**2)**3)==0
assert [diff(t32**a,t32).subs(t32,0) for a in (3,2)]==[0,0]

# Secs. 21-25 in the boundary manuscript. Surface cohomology and the
# weighted degrees in the Du Val table. The product computes the Milnor
# number via the Hilbert series of the graded Jacobian complete intersection.
g33,r33,h33,a33,k33,f33 = symbols("g33 r33 h33 a33 k33 f33")
par33 = (2*g33-2+k33)*r33+a33 - (f33-a33)
assert expand(par33-((2*g33-2)*r33+2*a33+k33*r33-f33))==0
for rank33, weights33, degree33, cox33 in (
    (r33, (r33+1,r33+1,2), 2*r33+2, r33+1),
    (r33, (r33-1,r33-2,2), 2*r33-2, 2*r33-2),
    (6, (6,4,3), 12, 12),
    (7, (9,6,4), 18, 18),
    (8, (15,10,6), 30, 30),
):
    x33,y33,z33 = weights33
    assert expand((sum(weights33)-degree33)*cox33-degree33)==0
    assert expand((degree33-x33)*(degree33-y33)*(degree33-z33)
                  -rank33*x33*y33*z33)==0
chi33 = (1+r33)*(2-2*g33)-r33*h33*(2*g33-2)
assert expand(2-2*g33-chi33-r33*(h33+1)*(2*g33-2))==0

# Secs. 26-31 of the boundary manuscript.
n34,h34,e34,k34 = symbols("n34 h34 e34 k34")
tangent34 = n34 + h34
assert expand(tangent34 - (1+h34) - (n34-1))==0
assert expand(tangent34 - (k34-e34) - n34 - (h34-k34+e34))==0
# Quadratic discriminant and adjunction, written additively.
K34,L34 = symbols("K34 L34")
detN34 = K34 + L34
div34 = 3*L34-2*detN34
assert expand(L34-(2*K34+div34))==0
u34,b34,z34,t34,A34 = symbols("u34 b34 z34 t34 A34")
f34 = u34*z34**2 + t34*b34*z34+t34**2*A34
c34 = -t34*b34/(2*u34)
assert simplify(diff(f34,z34).subs(z34,c34))==0
assert simplify(f34.subs(z34,c34)-t34**2*(A34-b34**2/(4*u34)))==0
for p34 in range(2,60):
    assert 2*(-2)+2*p34 >= 0
    assert max(0,3-p34)==int(p34==2)

# Secs. 32-36 of the boundary manuscript. The correction sigma is the
# length of the missing regular differentials on normalized curves.
q035,b035,b135,sg35,h035,h135,e35,f035,f135,s35,w35,n35,g35 = symbols(
    "q035 b035 b135 sg35 h035 h135 e35 f035 f135 s35 w35 n35 g35")
wm35 = 2*n35+2-w35-2*s35
im35 = s35+f035+f135-1
chiA35 = wm35/2-1+im35-g35
left35 = chiA35+b035+b135+g35-e35-sg35
right35 = n35-1+q035+h035-h135
delta35 = b035+f035-q035
eps35 = h035-f135+e35
assert expand(left35-right35-(delta35+b135-sg35+h135-w35/2-eps35))==0
# A conic bundle with simple discriminant. For g >= 2 use 3g-3+p >= 3.
cases35 = []
for g_35, p_35 in product(range(12), range(40)):
    if g_35==0 and p_35<2 or g_35==1 and p_35==0:
        continue
    h1_35 = int((g_35,p_35)==(0,2))
    h0_35 = 3*g_35-3+p_35+h1_35
    if h0_35<=1:
        cases35.append((g_35,p_35,h0_35,h1_35))
assert cases35==[(0,2,0,1),(0,3,0,0),(0,4,1,0),(1,1,1,0)]

# Secs. 38-43 of the boundary manuscript. Check the finite order
# monodromy trace on the suspension X^2+UV+t^k and its invariant rank.
for k36 in range(1,201):
    traces36 = [(-1)**j*(k36*int(j%k36==0)-1) for j in range(2*k36)]
    assert sum(traces36)==2*k36*int(k36%2==0)
    assert k36-1-int(k36%2==0)==2*((k36-1)//2)
    assert (1+(k36-1)//2<=2)==(k36<=4)
assert [(i,j) for i,j in product(range(1,10),repeat=2)
        if 2+(i-1)//2+(j-1)//2<=2]==[(1,1),(1,2),(2,1),(2,2)]
g36,d36,m36,beta36 = symbols("g36 d36 m36 beta36")
assert expand(beta36+m36+(4*g36-4+d36+1-g36)
              -(beta36+3*g36-3+d36+m36))==0
# Critical value of the leading deformed quadratic in the double-root chart.
b036,b136 = symbols("b036 b136")
a36 = u34**2*z34**2+(b036+b136*u34)*z34
c36 = -(b036+b136*u34)/(2*u34**2)
assert simplify(diff(a36,z34).subs(z34,c36))==0
assert simplify(a36.subs(z34,c36)+(b036+b136*u34)**2/(4*u34**2))==0

# Residues in Sec. 44 of the boundary manuscript.
a036,a136,by36,bz36 = symbols("a036 a136 by36 bz36")
b36 = b036+b136*u34
assert expand(diff((a036+a136*u34)*b36**2,u34).subs(u34,0)
              -2*a036*b036*(b136+a136*b036/(2*a036)))==0
y36,z36 = symbols("y36 z36")
fy36 = u34*y36*z36+by36*y36+bz36*z36
assert simplify(fy36.subs({y36:-bz36/u34,z36:-by36/u34})+by36*bz36/u34)==0

# Secs. 45-49 of the boundary manuscript. In the rank-two case, the
# normal coordinates are the r constant terms and one period l. Once
# b1_i is expressed in those coordinates, only a unit times b0_i*l
# survives in the derivative along the line b0=0.
for count37 in range(1,9):
    vec37 = symbols(f"t0:{count37}")
    units37 = symbols(f"u0:{count37}")
    scales37 = symbols(f"s0:{count37}")
    l37 = symbols("l37")
    origin37 = {x:0 for x in vec37}
    for i37, z37 in enumerate(vec37):
        eq37 = z37*(units37[i37]*l37+scales37[i37]*z37)
        assert diff(eq37,l37).subs(origin37)==0
        for j37, var37 in enumerate(vec37):
            assert diff(eq37,var37).subs(origin37)==int(i37==j37)*units37[i37]*l37

# Secs. 51, 55 of the boundary manuscript. Residue from the two
# equations and the critical value of their pencil on the rescaled chart.
aa38,bb38,v38,eta38,m38 = symbols("A38 B38 v38 eta38 M38")
a038,a138,e038,e138 = symbols("a038 a138 e038 e138")
a38 = a038 + a138*u34
e38 = e038 + e138*u34
polar38 = e38*(-u34*aa38*bb38+a38*aa38**2)
xi38 = -diff(e38*a38,u34).subs(u34,0)/e038
assert simplify(diff(polar38,u34).subs(u34,0)
                + e038*aa38*(bb38+xi38*aa38))==0
pencil38 = a38*v38**2+bb38*v38+m38+eta38*(u34*v38+aa38)
vc38 = -(bb38+u34*eta38)/(2*a38)
val38 = m38+aa38*eta38-(bb38+u34*eta38)**2/(4*a38)
assert simplify(diff(pencil38,v38).subs(v38,vc38))==0
assert simplify(pencil38.subs(v38,vc38)-val38)==0
assert diff(val38,eta38).subs(u34,0)==aa38
assert simplify(pencil38.subs(v38,-aa38/u34) - m38
                + aa38*bb38/u34 - a38*aa38**2/u34**2)==0

# Short class manuscript, Secs. 89-92. Compare integrands to the
# slice mass t^h and the lower volume profile t^q/P, q=h+2 or h+3.
B39,P39,R39,t39 = symbols("B39 P39 R39 t39", positive=True)
for h39 in (1,2,3):
    assert simplify(t39**4 * B39*R39*t39**h39/P39
                    / (t39**(h39+2)/P39) - B39*R39*t39**2)==0
# On the final five-dimensional plateau the two bounds have equal
# size at t=(P/B)^(1/3); here we compare their fourth powers.
t_cross39 = (P39/B39)**R(1,3)
assert simplify((P39/t_cross39)**2-B39*P39*t_cross39)==0
assert simplify(B39*P39*t_cross39-(P39*B39**R(1,2))**R(4,3))==0
r39,u39,s39 = symbols("r39 u39 s39", positive=True)
assert simplify((r39*u39*s39)**2/(u39*s39)**3-r39**2/(u39*s39))==0

# Short class manuscript, Secs. 93 and 95. The horizontal plane is
# generated by real frame directions 1 and 3. Check the form identity
# used for the Hopf period on every pair of real basis covectors.
assert hodge_star19(6,theta14) == {k:-I*v for k,v in theta14.items()}
for j40 in range(1,7):
    for a40,b40 in combinations(range(1,7),2):
        coeff40 = exterior_product({(j40,):1},{(a40,b40):1},theta14)
        rhs40 = contraction(j40,theta14).get((a40,b40),0)
        assert simplify(coeff40.get(tuple(range(1,7)),0)-I*rhs40)==0

# Secs. 97 and 102 of the short class manuscript. Dyadic interpolation
# and the order of the pullback of the degree-four cyclic group generator.
assert R(4,5)-2*R(1,5)==R(2,5)
for l41,t41 in product(range(1,101),repeat=2):
    k41 = l41*t41
    den41 = l41//gcd(l41,t41)
    assert k41//gcd(k41,t41**2)==den41
    assert l41**2//gcd(k41,l41**2)==den41

# Limit duality, Sec. 7. Verify the ordered-triangle sign and the
# second cancellation on the alternating boundary of a tetrahedron.
# The error array need not be alternating.
def orientation42(indices):
    return (-1)**sum(x > y for k, x in enumerate(indices) for y in indices[k+1:])

def triangle_pairing42():
    f, g, h = (symbols(name+"0:4") for name in ("f42_", "g42_", "h42_"))
    err = symbols("e42_0:16")
    total = 0
    for a, b, c in product(range(4), repeat=3):
        if len({a,b,c}) < 3:
            continue
        missing = 6-a-b-c
        z = orientation42((missing,a,b,c))
        def edge(i, j):
            return g[i]*(h[i]-h[j])+err[4*i+j]
        total += z*(-f[a]*(edge(b,c)-edge(a,c)+edge(a,b))
                    - f[a]*g[b]*h[c]+(f[a]-f[b])*err[4*b+c])
    assert expand(total) == 0
triangle_pairing42()

# Limit duality, Sec. 11. Differentiate q times the inverse Gram
# matrix at a nonorthogonal frame. Use formal symmetric Hessians.
def cofactor_divergence43():
    from sympy import Matrix
    gram = Matrix([[4,1,-1,2],[1,5,2,0],[-1,2,3,1],[2,0,1,6]])
    assert gram.is_positive_definite
    inv = gram.inv()
    def h(i,j,k):
        return symbols(f"H43_{i}_{min(j,k)}_{max(j,k)}")
    def dg(a,b,c):
        return h(a,b,c)+h(b,a,c)
    for i in range(4):
        coeff = 0
        for j,a,b in product(range(4), repeat=3):
            coeff += ((inv[i,j]*inv[a,b]/2-inv[i,a]*inv[b,j])*dg(a,b,j)
                      + inv[i,j]*inv[a,b]*h(j,a,b))
        assert expand(coeff) == 0
cofactor_divergence43()

# Limit duality, Secs. 27--29. The potential uses the *negative*
# translation velocity, and the two local stars change sign together.
def signed_periods44():
    x, y = symbols("x44 y44", real=True)
    re = {(1,3,4):x,(2,3,4):-y}
    im = {(1,3,4):y,(2,3,4):x}
    v = Matrix(symbols("v44_0:4"))
    for eps in (1,-1):
        vol = {(1,2,3,4):eps}
        moved = contract16(-v,vol)
        def dual(form):
            return {k:eps*a for k,a in hodge_star19(4,form).items()}
        for form in (re,im):
            assert expand(sum(a*moved.get(k,0) for k,a in form.items())
                          -eval24(dual(form),v))==0
        assert exterior_product(dual(re),dual(im))=={(1,2):x**2+y**2}
        frame = Matrix([[2,1,0,1],[1,2,1,0],[0,1,2,1],[1,0,1,3]])
        frame[:,0] *= eps
        jac = abs(frame.det())
        assert jac > 0 and frame.det()==eps*jac
        form = {k:symbols("u44_"+"".join(map(str,k))) for k in combinations(range(1,5),3)}
        coeff = frame.inv()*Matrix([dual(form)[(i,)] for i in range(1,5)])
        for j in range(4):
            val = eval24(form,*(frame[:,i] for i in range(4) if i!=j))
            assert expand(val-(-1)**(j+1)*jac*coeff[j])==0
        for i,j in combinations(range(4),2):
            k,l = sorted(set(range(4))-{i,j})
            value = eval24(form,v,frame[:,k],frame[:,l])
            dv = frame.inv()*v
            rhs = orientation42((i,j,k,l))*jac*(coeff[j]*dv[i]-coeff[i]*dv[j])
            assert expand(value-rhs)==0
signed_periods44()

# Limit duality, Section 30. Velocity -v in a degree-one bump in three
# dimensions gives the negative dual, and division by the signed top period
# removes the orientation choice. The density is measured in the original metric.
def top_period45():
    x,y,z,w,c = symbols("x45 y45 z45 w45 c45",real=True)
    v = Matrix(symbols("v45_0:3"))
    B = {(2,3):x,(1,3):-y,(1,2):z}
    G = Matrix([[1,I*z,-I*y],[-I*z,1,I*x],[I*y,-I*x,1]])
    assert expand(G.det() - 1+x*x+y*y+z*z)==0
    for eps in (1,-1):
        moved = contract16(-v,{(1,2,3):eps})
        increment = w*sum(t*moved.get(k,0) for k,t in B.items())
        assert expand(increment+eps*w*eval24(hodge_star19(3,B),v))==0
        assert expand(-c*increment/(eps*c)-w*v.dot(Matrix([x,y,z])))==0
    assert expand(w**2*(x*x+y*y+z*z+G.det())-w**2)==0
top_period45()

# Limit duality, Sections 35–37. Normal form of a real three-plane,
# the two angular contractions, and the symmetry test in the six-space.
def real_character46():
    from sympy import eye, zeros, linear_eq_to_matrix
    k,s,w = symbols("k46 s46 w46",real=True)
    l = Matrix(symbols("l46_1:4",real=True))
    E = eye(6)
    H = E[:,0].row_join(k*E[:,1]+s*E[:,2]).row_join(E[:,4])
    V = (s*E[:,1]-k*E[:,2]).row_join(E[:,3]).row_join(E[:,5])
    J0 = zeros(6)
    for j in range(0,6,2):
        J0[j,j+1] = -1
        J0[j+1,j] = 1
    M = V.T*J0*H
    assert M==Matrix.diag(s,s,1) and M.det()==s**2
    def holom(A):
        return Matrix([list(A[2*j,:]+I*A[2*j+1,:]) for j in range(3)]).det().expand()
    assert holom(H)==s
    for j in range(3):
        cols = H.copy()
        cols[:,j] = V*l
        im = holom(cols).as_real_imag()[1]
        assert expand(im.subs(k**2,1-s**2)-s*(M.inv()*l)[j])==0
    G = H.row_join(V*l)
    kap = G.T*J0.T*G
    paired = kap[0,1]*kap[2,3]-kap[0,2]*kap[1,3]+kap[0,3]*kap[1,2]
    assert expand(paired-k*l[2])==0
    P = Matrix(6,6,symbols("p46_0:36"))
    for a,b in ((0,1),(R(3,5),R(4,5)),(-R(3,5),R(4,5))):
        frame = H.row_join(V).subs({s:b,k:a})
        assert frame.T*frame==eye(6)
        J = frame.T*J0*frame
        equations = [S[i,j]-S[j,i] for S in (P,J*P)
                     for j in range(3,6) for i in range(j)]
        rows = linear_eq_to_matrix(equations,list(P))[0]
        full = equations+list(P-P.T)+list(J*P+P*J)+[P.trace()]
        assert rows.rank()==linear_eq_to_matrix(full,list(P))[0].rank()==24
    exponent = R(5,4)
    assert 6*exponent**2 < (2+exponent)**2
real_character46()

# Limit duality, Sections 38–40. The transverse derivative, the two
# factors in the divergence, and the signed curl in a Lagrangian plane.
def weighted_euler47():
    from sympy import eye
    k,s = symbols("k47 s47",real=True)
    K = Matrix([[0,-k,0],[k,0,0],[0,0,0]])
    M = Matrix.diag(s,s,1)
    E = Matrix.diag(1,1,0)
    assert (-K*K+M.T*E*M-E).applyfunc(lambda x: expand(x).subs(s**2,1-k**2))==Matrix.zeros(3)
    c,b,Q,dZ = symbols("c47 b47 Q47 dZ47")
    assert expand(b*Q*(2*c-2*dZ)+b*dZ*Q+b*Q*dZ-2*c*b*Q)==0
    a,d,e,f,g,h,j = symbols("a47 d47 e47 f47 g47 h47 j47")
    A = [Matrix([[a,d,e],[d,f,g],[e,g,-a-f]]),
         Matrix([[d,f,g],[f,h,j],[g,j,-d-h]]),
         Matrix([[e,g,-a-f],[g,j,-d-h],[-a-f,-d-h,-e-j]])]
    unit = eye(3)
    z = Matrix([symbols("z47"),symbols("t47"),0])
    for sign in (1,-1):
        n = sign*Q*unit[:,2]
        w = n.cross(z)
        assert w.cross(n)==Q**2*z
        dN,dW = [],[]
        for i,S in enumerate(A):
            dN.append(S*n)
            dz = (2*E-unit)*S*z+c*E[:,i]
            dw = (S*n).cross(z)+n.cross(dz)
            assert (dw+S*w-c*n.cross(unit[:,i])).applyfunc(expand)==Matrix.zeros(3,1)
            dW.append(dw)
        def curl(col):
            return sum((unit[:,i].cross(x) for i,x in enumerate(col)),Matrix.zeros(3,1)).applyfunc(expand)
        assert curl(dN)==Matrix.zeros(3,1) and curl(dW)==2*c*n
        assert expand(sum((dW[i].cross(n)+w.cross(dN[i]))[i] for i in range(3))-2*c*Q**2)==0
weighted_euler47()

# Limit duality, Sections 41–46: radial Hessian, integrated difference
# and the exponent in the product obstruction.
def radial_deficit48():
    n,u=symbols("n48 u48", positive=True)
    F=Function("F48")(u)
    a,b=diff(F,u),diff(F,u,2)
    lap=n*a+2*u*b
    hsq=n*a*a+4*u*a*b+4*u**2*b**2
    assert expand((n-1)*a*a+(a+2*u*b)**2-hsq)==0
    assert expand(a*lap+2*u*b*(a+2*u*b)-hsq)==0
    assert simplify((lap**2-hsq)*u**(n/2-1)
                    -2*(n-1)*diff(u**(n/2)*a*a,u))==0
    assert simplify(diff(2*u*a*a,u)*u*a-2*u*a*a*(a+2*u*b))==0
    assert 1/(R(1,20)+R(2,5))==R(20,9)>2
radial_deficit48()

# Limit duality, Sections 47–51: the angular normalization, the
# anti-complex-linear part, the transverse trace and the cutoff exponents.
def complex_character49():
    from sympy import eye
    D,t,d = symbols("D49 t49 d49", positive=True)
    delta = 6*D**4*t/d**(R(1,3))
    assert simplify(t/(R(1,6)*D**-6)/(D**2*d**R(1,3))-delta)==0
    assert simplify(delta**3*d-216*D**12*t**3)==0
    a,b,x,y,u,v,l,m,c,s,q,j = symbols("a49 b49 x49 y49 u49 v49 l49 m49 c49 s49 q49 j49")
    J = Matrix([[0,-1],[1,0]])
    R0 = Matrix([[c,s],[s,-c]])
    alpha = Matrix([u,v])
    A = Matrix([a,b])
    P0 = Matrix([[l,-m],[m,l]])
    K0 = Matrix([[x,-y],[-y,-x]])
    assert R0*J+J*R0==Matrix.zeros(2)
    blocks=[]
    for i,K in enumerate((K0,J*K0)):
        E=eye(2)[:,i]
        blocks.append(A.dot(E)*alpha-(J*A).dot(E)*J*alpha
                      -R0.T*K*R0*alpha+2*j*R0.T*P0*E)
    F=Matrix.hstack(*blocks)
    assert (F-F.T).applyfunc(expand)==Matrix.zeros(2)
    assert (F*J+J*F).applyfunc(expand)==Matrix.zeros(2)
    hess = F.row_join(q*alpha).col_join((q*alpha).T.row_join(Matrix([-A.dot(alpha)])))
    assert (hess-hess.T).applyfunc(expand)==Matrix.zeros(3)
    assert expand(hess.trace()+A.dot(alpha))==0
    assert R(2,5)+R(3,5)==1 and 3-R(5,3)>1
complex_character49()

# Limit duality, Sections 52–55: expansion of the comparison constant,
# the two spectral weights, the maximal-ratio iteration and dimensions.
def record_scales50():
    b,u,t,e = symbols("b50 u50 t50 e50")
    for r,beta in ((1,R(1,3)),(2,0)):
        spectrum = [-beta]*r+[1-beta]*(3-r)
        assert sum(spectrum)==sum(x*x for x in spectrum)==1
        generic = [-t]*r+[1-t]*(3-r)
        assert expand(sum(x*x for x in generic)-sum(generic)**2/3)==R(2,3)
    assert expand(6-2*b*u+b**2*(R(2,3)+u**2/3)-(1+2*b/3)**2
                  -(b*u-3)**2/3-2*(b-3)**2/9)==0
    assert 3*R(3,2)/(3+R(3,2))==1
    assert 1/(1-R(2,5))==R(5,3)<R(7,4)<R(15,8)<2
    for g,c in ((R(1,3),R(3,2)),(1,R(5,2))):
        assert expand(3+e-(1-g*e)*R(3,2)-R(3,2)-c*e)==0
    for seq in ([2,-3,0,8,1,1,-7],[0,1,-6,3,7,6,5,-3]):
        vals=[R(x)-j*R(15,8) for j,x in enumerate(seq)]
        env=[max(vals[j:]) for j in range(len(vals))]
        for j in range(len(vals)-1):
            assert 0<=env[j]-env[j+1]<=max(0,vals[j]-vals[j+1])*int(bool(vals[j]==env[j]))
record_scales50()

# Limit duality, Sections 56–58. Two-scale mass, the anti-invariant
# normal block and integral corrections on rooted trees.
def second_torus51():
    t,s,x,y,b = symbols("t51 s51 x51 y51 b51", positive=True)
    assert simplify(t**-3*(t/s)**4-t/s**4)==0
    J = Matrix([[0,-1],[1,0]])
    W = Matrix([[x,y],[y,-x]])
    assert W+J.T*W*J==Matrix.zeros(2)
    assert (W.T*W).trace()==2*(x*x+y*y)
    assert 3+b-R(4,3)*(1-b)==R(5,3)+R(7,3)*b
    for n in range(2,35):
        for period in (1,3,19,10**12+1):
            a = [period*(j*j-7*j)+13 for j in range(n)]
            shifts = [(a[j]-a[(j+1)%n])//period for j in range(n)]
            assert sum(shifts)==0
            residual = [shifts[j-1] for j in range(n)]
            balance = residual.copy()
            for j in reversed(range(1,n)):
                parent = (j-1)//2
                coefficient = balance[j]
                assert abs(coefficient)<=sum(map(abs,shifts))
                balance[j]-=coefficient
                balance[parent]+=coefficient
            assert not any(balance)
second_torus51()

# Limit duality, Sections 59–65. Dyadic Schur sum, bump normalizations,
# and the diameter powers after comparison of two integral periods.
def moving_angles52():
    for J in range(80):
        schur = J+1+sum(2*(J+1-k)*R(1,2**k) for k in range(1,J+1))
        assert schur==3*(J+1)-4+R(2,2**J)
        assert schur<=3*(J+1)
    t,s,v,D,n,L,Q = symbols("t52 s52 v52 D52 n52 L52 Q52", positive=True)
    rho = s/t
    assert simplify(t**3*rho**4*L/rho*Q-s**3*L*Q)==0
    assert simplify(t*s*v/s**2-t*v/s)==0
    assert simplify((6*D**4*t*n/Q)**3-216*D**12*t**3*n**3/Q**3)==0
    assert R(3,12)==R(1,4)
    for j in range(1,51):
        for a,b in [(2,7),(91,1),(-4,8)]:
            labels = [(k*k+11*k)%13+(-1)**k*b for k in range(j+1)]
            degrees = [a+k*19 for k in labels]
            winding = [(degrees[k]-degrees[k+1])//19 for k in range(j)]
            assert sum(winding)==labels[0]-labels[-1]
moving_angles52()

# Limit duality, Sections 66–69. Fourth powers at the cutoff, conditional
# probability constants and the Chern intersection normalization.
def motion_curvature53():
    t,B,A,D,n,d,c,Q,J = symbols("t53 B53 A53 D53 n53 d53 c53 Q53 J53", positive=True)
    assert simplify((t**3*B)/(t*B**R(1,2))**2-t)==0
    assert simplify((t**3*A**2)/(t*A)**2-t)==0
    assert simplify((t**-2)*(t**3/(J*t**2))-(J*t)**-1)==0
    for k in range(64):
        x = R(1,2*(k+1))
        assert (1-x)**(k+1)>=R(1,2)
        assert R(1,4*(k+1))<=x*(1-x)**k
    for j in range(2,100):
        assert j**6*R(1,j**10)==R(1,j**4)
    q = 6*D**4*t*n/d**R(1,3)
    assert simplify(t**2*D**4*c/d**R(1,3)-q*t*c/(6*n))==0
    assert simplify((6*D**4*t*n/q)**3-d)==0
motion_curvature53()

# Limit duality, Sections 70–74. Elementary exponents and a general
# su(2) block on the complex two-plane perpendicular to W.
def critical_curvature54():
    x,y,q = symbols("x54 y54 q54", real=True)
    A = Matrix([[0,-q,y,-x],[q,0,-x,-y],[-y,x,0,-q],[x,y,q,0]])
    J = Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,1],[0,0,-1,0]])
    assert A+A.T==Matrix.zeros(4)
    assert A*J==J*A and (A*J).trace()==0
    h = Matrix([x,y,q,0])
    a = Matrix([x,y,0,0])
    nu = Matrix([0,0,0,1])
    l2 = x**2+y**2+q**2
    assert -A*nu==h and A*A==-l2*Matrix.eye(4)
    B = A-nu*h.T
    dh = (A*nu*h.T-A*B).applyfunc(expand)
    assert dh==(l2*Matrix.eye(4)-2*h*h.T).applyfunc(expand)
    assert expand(dh[:2,:2].trace()+2*q*q)==4*q*q
    assert expand((2*h.T*dh*a)[0]+2*l2*(x*x+y*y))==0
    # Young and Hölder exponents in the third-order integral.
    assert R(3,4)*R(2,3)==R(3,4)*R(1,3)+R(1,4)==R(1,2)
    assert R(1,3)+R(2,3)*R(1,2)==R(2,3)
    assert R(2,5)+R(1,2)<1
    assert 3-4+2==1
critical_curvature54()

# Limit duality, Sections 75–78. Start from four general su(3) matrices
# and impose only linear equations. The residual in the square identity
# is precisely the sum of traces of the squares of the adjoint maps.
def nilpotent_vertical55():
    from sympy import solve
    h = [0,1]
    v = [3,4,2,5]
    X = symbols("v55_0:32")
    S = {}
    for i,j in enumerate(v):
        a,b,c,d,e,f,g,t = X[8*i:8*i+8]
        A = Matrix([[0,-a,-b],[a,0,-c],[b,c,0]])
        B = Matrix([[d,f,g],[f,e,t],[g,t,-d-e]])
        S[j] = Matrix.vstack(A.row_join(-B),B.row_join(A))
    def br(i,j):
        return S[i][:,j]-S[j][:,i]
    pairs = list(combinations(v,2))
    eq = [br(i,j)[k] for i,j in pairs for k in h]
    eq += [sum(br(i,j)[j] for j in v) for i in v]
    eq += [S[i][1,0] for i in v[:2]]
    sol = solve(eq,X,dict=True)[0]
    S = {j:T.subs(sol) for j,T in S.items()}
    assert br(3,4)==Matrix.zeros(6,1)
    T = [Matrix([[S[i][j,z] for i in v] for j in v]) for z in h]
    assert all(t==t.T for t in T)
    h2 = sum(t.trace()**2 for t in T)
    B2 = sum(2*S[i][1,0]**2 for i in v)
    c2 = sum(br(i,j).dot(br(i,j)) for i,j in pairs)
    adj = [Matrix([[br(i,j)[k] for j in v] for k in v]) for i in v]
    tr = sum((a*a).trace() for a in adj)
    assert expand(c2-2*B2-4*h2-tr)==0
    def vertical(i,j):
        return ((S[i]*S[j]-S[j]*S[i])[i,j]
                -sum(br(i,j)[k]*S[k][i,j] for k in v))
    curv = 2*sum(vertical(i,j) for i,j in pairs)
    assert expand(curv+(c2+tr)/2+h2-sum((t*t).trace() for t in T))==0
    for r in (2,3):
        assert r-1+2*(3-r)<=3
    assert R(3,4)*R(2,3)+R(1,4)==R(3,4)
nilpotent_vertical55()

# Limit duality, Sections 79–82. Derivatives of the horizontal projector,
# both gradient cross terms, and the Codazzi skew part with both orders.
def horizontal_projector56():
    r = symbols("r56")
    a,b = symbols("a56 b56")
    h = [0,1]
    v = [2,3,4,5]
    V = symbols("v56_0:4")
    Z = symbols("z56_0:20")
    D = [Matrix.zeros(6) for _ in range(6)]
    P = Matrix.diag(1,1,0,0,0,0)
    H = [Matrix.zeros(4),Matrix.zeros(4)]
    for i in h:
        for (j,k),value in zip(combinations(range(5),2),Z[10*i:10*i+10]):
            H[i][j,k-1] = H[i][k-1,j] = value
        for j,m in enumerate(v):
            for k,n in enumerate(v):
                D[m][i,n] = D[m][n,i] = H[i][j,k]
    for n,y in zip(v,V):
        D[0][1,n] = D[0][n,1] = -y
        D[1][0,n] = D[1][n,0] = y
    I = range(6)
    grad = Matrix([a,b,0,0,0,0])
    A = [r*D[i]+grad[i]*P for i in I]
    div = sum((A[i][i,:].T for i in I),Matrix.zeros(6,1))
    mean = Matrix([H[0].trace(),H[1].trace(),0,0,0,0])
    assert (div-grad-r*mean).applyfunc(expand)==Matrix.zeros(6,1)
    mixed = sum(A[i][j,k]*A[j][i,k] for i,j,k in product(I,repeat=3))
    alt = sum((A[i][j,k]-A[j][i,k])**2 for i,j,k in product(I,repeat=3))
    assert expand(alt/2+mixed-sum((M*M).trace() for M in A))==0
    hh = sum((T*T).trace() for T in H)
    bb = 2*sum(y**2 for y in V)
    assert expand(mixed-grad.dot(grad)-r**2*(hh-bb))==0
    rr = hh-bb-3*mean.dot(mean)
    assert expand(div.dot(div)-mixed+r**2*rr
                  +2*r**2*mean.dot(mean)-2*r*grad.dot(mean))==0
    assert R(1,8)+R(1,8)+R(1,4)==R(1,2)
    assert 2-R(4,3)==R(2,3)
    assert R(3,4)+R(1,4)==1
horizontal_projector56()

# Limit duality, Sections 83–86. An arbitrary harmonic cubic on a real
# three-plane, the skew block and mixed projector contractions.
def abelian_ideal57():
    x,y,z,u,w,k,p,q = symbols("x57 y57 z57 u57 w57 k57 p57 q57")
    K = Matrix([[0,-k,0],[k,0,0],[0,0,0]])
    C = [Matrix([[u-q,p,-x],[p,q,-y],[-x,-y,-u]]),
         Matrix([[p,q,-y],[q,w-p,-z],[-y,-z,-w]]),
         Matrix([[-x,-y,-u],[-y,-z,-w],[-u,-w,x+z]])]
    L = K-C[2]
    I = range(3)
    H,N,V = [0,1],[3,4],[2,3,4,5]
    assert all(t.trace()==0 and t==t.T for t in C)
    assert all(C[i][:,j]==C[j][:,i] for i,j in product(I,repeat=2))
    O = Matrix.zeros(3)
    D = []
    for i in I:
        A = K if i==2 else K[:,i]*Matrix([[0,0,1]])
        if i!=2: A = A-A.T
        D.append(Matrix.diag(A,A))
    for t in C:
        D.append(Matrix.vstack(O.row_join(-t),t.row_join(O)))
    def bracket(i,j):
        return D[i][:,j]-D[j][:,i]
    for i in I:
        assert bracket(2,i+3)[3:,0]==L[:,i]
        for j in I: assert bracket(i+3,j+3)==Matrix.zeros(6,1)
    def vert(i,j):
        return D[i]*D[j]-D[j]*D[i]-sum(
            (D[r]*bracket(i,j)[r] for r in V),Matrix.zeros(6))
    P = Matrix.diag(1,1,0,0,0,0)
    Q = Matrix.diag(0,0,0,1,1,0)
    A = [d*P-P*d for d in D]
    B = [d*Q-Q*d for d in D]
    assert sum((a[:,i] for i,a in enumerate(A)),Matrix.zeros(6,1))==Matrix.zeros(6,1)
    b = sum((a[:,i] for i,a in enumerate(B)),Matrix.zeros(6,1))
    assert b[:2,0]==C[2][:2,2]
    pair = sum(A[i][j,l]*B[j][i,l] for i,j,l in product(range(6),repeat=3))
    curv = -sum(vert(i,j)[i,j] for i in V for j in N)
    assert expand(pair-curv)==0
    assert expand(pair+sum(C[i][j,l]**2 for i,j,l in product(H,H,I)))==0
    assert expand((L*L).trace()/2+k*k-u*u-w*w-x*x-x*z-z*z-y*y)==0
    assert expand(L.subs({x:0,w:0}).det()-z*(y**2-k**2-u**2))==0
abelian_ideal57()

# Limit duality, Sections 87–89. Apply both derivatives in the
# six-dimensional contraction, retaining all normal slots. The horizontal
# symmetric derivative cancels separately against its own squared norm.
def cubic_square58():
    from itertools import combinations_with_replacement
    from sympy import zeros
    I = range(3)
    v = iter(symbols("c58_0:10"))
    c = {key:next(v) for key in combinations_with_replacement(I,3)}
    C = [Matrix([[c[tuple(sorted((i,j,k)))] for k in I] for j in I]) for i in I]
    gram = Matrix([[ (a*b).trace() for b in C] for a in C])
    normal = 0
    contraction = 0
    commutators = 0
    for a,b in product(I,repeat=2):
        A = sum((C[a][b,r]*C[r] for r in I),zeros(3))
        normal += (A*A).trace()
        R = C[b]*C[a]-C[a]*C[b]
        commutators += (R.T*R).trace()
        contraction += sum(R[l,k]*C[b][k,m]*C[a][l,m]
                           for k,l,m in product(I,repeat=3))
    assert expand(normal-(gram*gram).trace())==0
    assert expand(2*contraction+commutators)==0
    a,b,k1,k2,t = symbols("a58 b58 k58 l58 t58")
    X = Matrix([a,b])
    V = Matrix([0,t])
    G = Matrix([k1,k2])
    assert expand((X.dot(X)-a*a)*G.dot(V)-X.dot(V)*(X.dot(G)-a*k1))==0
cubic_square58()

# Limit duality, Sections 90–95. Rotation and stream vector, permitted
# positive angles in units of pi and the disc defect equation.
def flat_disc59():
    from sympy import cos, pi
    a,b = symbols("a59 b59")
    F = Matrix([[0,0],[a,b]])
    J = Matrix([[0,-1],[1,0]])
    e = Matrix([1,0])
    assert F.trace()**2==(F*F).trace()
    assert F*e-F.trace()*e==J*Matrix([a,b])
    orders = (2,3,4,6)
    assert [2*cos(2*pi/n) for n in orders]==[-2,-1,0,1]
    for m in range(3,20):
        r = R(2*m+1,m+1)
        assert 1<r<2 and 2*r-5 < -1
    sols = []
    for count in range(3):
        from itertools import combinations_with_replacement
        for ords in combinations_with_replacement(orders,count):
            rem = 2-sum(2-R(2,o) for o in ords)
            for corners in range(5):
                if (corners==0 and rem==0) or (corners>0 and R(corners,2)<=rem<corners):
                    sols.append((ords,corners))
    assert sols==[((),3),((),4),((2,),2),((3,),1),((4,),1),((2,2),0)]
flat_disc59()

# Mirror lattice, Sections 3–10. Exponents, parity operators and the
# Euclidean triangle equation. These checks do not verify the heat estimates.
def mirror_heat60():
    from itertools import combinations_with_replacement
    from sympy import zeros
    assert (R(3,4)+R(1,4))/2==R(1,2)
    assert R(1,2)-R(1,8)>0 and R(1,2)*R(1,4)==R(1,8)
    n = Matrix([R(3,5),R(4,5),0])
    T = zeros(4)
    T[1:,0] = n
    T[0,1:] = n.T
    P = T**2
    a,b = symbols("a60 b60")
    assert T**3==T and P**2==P and P.trace()==2
    for x in n:
        assert (x*T)*(a*P+b*T)==(a*P+b*T)*(x*T)
        assert x*T==(-x)*(-T)
    for l in range(1,8):
        assert expand((T*(a*P+b*T)**l).trace()-(a+b)**l+(a-b)**l)==0
    good = [I for I in combinations_with_replacement((2,3,4,6),3)
            if sum(R(1,j) for j in I)==1]
    assert good==[(2,3,6),(2,4,4),(3,3,3)]
mirror_heat60()

# Mirror lattice, Sections 11–16. The Euler functional is the cup product
# with e12*x1*x2 + e13*x1*x3 + e23*x2*x3. Check the orientation sign and
# the proper rotational fixed spaces, and the powers in the covering estimate.
def signed_euler61():
    from sympy import eye, pi, sin, cos, zeros
    x,y,z,f,g,h = symbols("x61 y61 z61 f61 g61 h61")
    E = Matrix([h,-g,f])
    assert E.dot(Matrix([x,y,z]))==x*h-y*g+z*f
    P = Matrix([[1,0,0],[0,0,1],[0,1,0]])
    assert P.det()==-1
    for d in (2,3,4,6):
        a = 2*pi/d
        C = Matrix([[cos(a),-sin(a)],[sin(a),cos(a)]])
        R3 = eye(3)
        R3[:2,:2] = C
        assert (eye(2)-C).det()!=0
        assert (R3-eye(3)).nullspace()==[Matrix([0,0,1])]
        assert R3.det()==1
    r,t,u,s = symbols("r61 t61 u61 s61",positive=True)
    assert simplify(t/r*(t**5/r**3)/t**4-t**2/r**4)==0
    assert r**4/(r**R(1,4))**4==r**3
    for vol,cost in [(t**3/r,r*t**3),(t**4/(r*u),r*u*t**2),
                     (t**5/(r*u*s),r*u*s*t)]:
        assert simplify(t**4*t**2/vol-cost)==0
signed_euler61()

# Mirror lattice, Sections 17–22. The second character can change by
# k times the first one. Coupling to the first Euler number, not the
# size of k, decides whether this matters.
def second_euler62():
    from sympy import eye, pi, sin, cos
    a,b,c,k = symbols("a62 b62 c62 k62")
    J = Matrix([a,b,c])
    x = Matrix([0,1,0])
    e = Matrix([1,0,0])
    assert expand(J.dot(x+k*e)-J.dot(x)-k*a)==0
    for d in (2,3,4,6):
        t = 2*pi/d
        C = Matrix([[cos(t),-sin(t)],[sin(t),cos(t)]])
        assert (eye(2)-C).rank()==2
        assert (d==2)==(C==-eye(2))
    r,u,s,t = symbols("r62 u62 s62 t62",positive=True)
    assert simplify(t/u*(t**5/(r*u*s))/t**4-t**2/(r*u**2*s))==0
    assert simplify(r*u**2*s/(r*s)**R(1,2)-u**2*(r*s)**R(1,2))==0
    assert simplify(t**4/(t**3/r)-r*t)==0
    # In a half turn, each block is a sum of - and + directions.
    # Projected W-rank <=1 on the first block and, if it has rank one,
    # on the first two together. List the surviving first two directions.
    excluded = {((1,0),(1,0)),((1,0),(1,1)),((0,1),(2,0))}
    left = set()
    for n,w in product(range(3),range(2)):
        if n+w==0 or n==2:
            continue
        if n+w>=2:
            left.add((n,w))
            continue
        for p,q in product(range(3-n),range(2-w)):
            if p+q>0 and ((n,w),(p,q)) not in excluded:
                left.add((n+p,w+q))
    assert left=={(1,1)}
second_euler62()

# Mirror lattice, Sections 23–29. Smoothing on the plane where the
# restriction of the Kähler form vanishes, and scale factors of periods.
def third_obstruction63():
    r,u,s,v,t = symbols("r63 u63 s63 v63 t63",positive=True)
    p = s**4/(r*u)
    assert simplify(t/u*(t**4/(r*u))/t**4-t/(r*u**2))==0
    assert simplify(r*u**2/(r*u)**R(1,2)-u*(r*u)**R(1,2))==0
    assert simplify(s**6/p-s**2*r*u)==0
    a,b,c,w = symbols("a63 b63 c63 w63")
    x,y,z = symbols("x63 y63 z63")
    # dG_ij = x_i-x_j on a triple intersection. The local values
    # of B need not be differences of potentials.
    def correction(d,B):
        return B+w*(d-y-B+b)+(1-w)*(d-z-B+c)
    assert expand(correction(x,a)-correction(y,b)-x+y)==0
    R3 = Matrix.diag(-1,1)
    assert R3.det()==-1
    assert (R3+Matrix.eye(2)).columnspace()==[Matrix([0,2])]
    assert simplify((r*u*s*v)/(s*u)-r*v)==0
    assert simplify((r*u*s*v)/(s*r)-u*v)==0
third_obstruction63()

# Mirror lattice, Sections 30–36. Change of the section of the
# torus fibre, the mixed signs and the cost of clearing torsion.
def circle_tower64():
    n,p,q,d,t = symbols("n64 p64 q64 d64 t64")
    c3,c4 = Matrix([1,0]),Matrix([0,1])
    assert (p*(c3+d*c4)+(q-p*d)*c4).expand()==p*c3+q*c4
    assert Matrix([[1,0],[d,1]]).inv()*Matrix([p,q])==Matrix([p,q-p*d])
    # Projection to W drops the n2 term.
    pr = Matrix([[0,1,0,0],[0,0,0,1]])
    v2 = pr*Matrix([0,0,-t,1])
    assert Matrix.hstack(pr*Matrix([n,1,0,0]),v2).det()==1
    for m in range(1,60):
        for h in range(-m,m+1):
            k = m*h
            for J2 in (-3,0,2):
                a = -R(J2,2*m*m)
                val = J2+k*a
                if J2:
                    assert val*J2>0
                else:
                    assert val==0
    r,u,s,v = symbols("r64 u64 s64 v64",positive=True)
    vol = r*u*s*v
    for ell in [r,u]:
        assert simplify((1+r*u/s)*vol/(ell*v)-r*u/ell*(s+r*u))==0
circle_tower64()

# Mirror lattice, Sections 37–47. Probabilities for the support of
# a relative chain, scale of the coarea estimate and the comparison of
# circle integrals without dependence on the winding in the fourth circle.
def relative_sweep65():
    r,u,s,v,t,d,rho,h,k = symbols("r65 u65 s65 v65 t65 d65 rho65 h65 k65",positive=True)
    assert simplify((r*u/d**2)*(d**4/(r*u))-d**2)==0
    assert simplify(t/s*(t**5/(r*u*s))/t**4-t**2/(r*u*s**2))==0
    assert simplify((r*u*s*v)*s**4/(r*u)-s**4*s*v)==0
    assert simplify(rho**(-1)*rho**(-2)*rho**5-rho**2)==0
    assert simplify(s/(h*k*s**4)*(s**4*h*k)-s)==0
    a,b,z,p,q = symbols("a65 b65 z65 p65 q65")
    theta0,theta1 = Matrix([a,k]),Matrix([b,k])
    delta = Matrix([1,z])
    assert expand(Matrix.hstack(theta1,theta0).det()-k*(theta1-theta0).dot(delta))==0
    assert R(11,100)+R(2,5)<1
    # On reversing the orientation of both Y and circle 3, p is
    # unchanged. The class of circle 4 is unchanged and E reverses.
    rev = Matrix.diag(-1,1)
    assert -rev*Matrix([p,q])==Matrix([p,-q])
    assert rev*Matrix([0,1])==Matrix([0,1])
relative_sweep65()

# Signed directions on scalar + normal, and affine quotient distances.
def signed_action66():
    from sympy import Matrix, eye
    P,T = Matrix.diag(1,1,0),Matrix([[0,1,0],[1,0,0],[0,0,0]])
    U=Matrix.diag(1,-1,1)
    assert T**2==P and U*T*U==-T and P*T==T*P==T
    for sign in [1,-1]:
        v=Matrix([[1,sign,0]])
        assert v*P==v and v*T==sign*v
    a,b,c,d=symbols("a66 b66 c66 d66")
    for sign in [1,-1]:
        assert expand((a+sign*b)*(c+sign*d)-(a*c+b*d+sign*(a*d+b*c)))==0
    refl=Matrix.diag(1,1,-1,-1,-1,-1)
    u,v,w=[Matrix(symbols(f"{name}66_0:6")) for name in "uvw"]
    def affine(y):
        return refl*y+w
    assert affine(affine(u))==u+(eye(6)+refl)*w
    assert affine(u+v)==affine(u)+refl*v
    q=u-affine(v)
    assert expand(q.dot(q)-(affine(u)-v-(eye(6)+refl)*w).dot(
        affine(u)-v-(eye(6)+refl)*w))==0
    assert R(11,10)/R(9,10)<R(5,2)
    assert 4*(1-R(1,3))==R(8,3)
signed_action66()

# Heat traces on the two oriented lines, and the comparison after folding.
def edge_heat67():
    from sympy import Matrix, eye
    a,b,c,d,z,k=symbols("a67 b67 c67 d67 z67 k67")
    T=Matrix([[0,1],[1,0]])
    Q=Matrix([[a,b],[c,d]])
    plus,minus=(eye(2)+T)/2,(eye(2)-T)/2
    assert (plus*Q).trace()+(minus*Q).trace()==Q.trace()
    assert (plus*Q).trace()-(minus*Q).trace()==(T*Q).trace()
    for A in [T,eye(2)]:
        assert (A*A*Q).trace()==(A*Q*A).trace()==Q.trace()
        assert (T*A*A*Q).trace()==(T*A*Q*A).trace()==(T*Q).trace()
    assert R(1,2)+R(3,2)/3==1 and R(8,3)>1
    assert simplify((2*z-c)*k/(2*z*k)-(1-c/(2*z)))==0
    # The union of two balls has half the unfolded mass at a fixed point.
    assert (2*z-z)/(2*z)==R(1,2)
    assert R(4,3)**(-1)+R(4)**(-1)==1
edge_heat67()

# Noncollapsed order-two cone: unnormalized quadratic oscillation.
def half_energy68():
    r,a=symbols("r68 a68", positive=True)
    assert simplify(a*(2*r)**2/(a*r**2/2))==8
    assert 8 < 12 < 2**4
    assert 6-4==2
    # A fixed vector must be translated by a half period. Test both
    # projection indices, using units in which the full period is 2.
    for projected_step in [1,2]:
        for shift in range(-9,10):
            has_fixed_point=(shift%projected_step==0)
            if not has_fixed_point:
                assert projected_step==2 and shift%2==1
half_energy68()

# Local exception budgets and the two projections attached to edges.
def edge_planes69():
    from sympy import Matrix, cos, pi, sin
    a,t,p=symbols("a69 t69 p69",positive=True)
    for dim in [1,2]:
        for alpha in [1,R(1,2)]:
            cost=a**alpha*(t/a)**R(1,2)*p*(t/a)**(3+dim)/t**4
            assert simplify(cost/(a**(alpha-4)*p)-(t/a)**(dim-R(1,2)))==0
            assert R(8,3)-alpha>0
    e=Matrix([1,0])
    for n,v in [(2,0),(3,R(1,4)),(4,R(1,2)),(6,R(3,4))]:
        f=Matrix([cos(pi/n),sin(pi/n)])
        P,Q=e*e.T,f*f.T
        assert P**2==P and Q**2==Q
        assert (P*Q)**5*e==v**5*e
        assert v==0 or 0<v<1
edge_planes69()

# Two scales on the double cover and the traceless Hessian.
def edge_capacity70():
    from sympy import Matrix, sqrt
    d,t,r,u,p=symbols("d70 t70 r70 u70 p70",positive=True)
    cost=sqrt(r)*p/d**R(7,2)
    assert simplify((p/d**2)/cost-d**R(3,2)/sqrt(r))==0
    assert simplify(t**2*u**R(3,2)/sqrt(r)/(t**3/r)-sqrt(r*u)*(u/t))==0
    # A diagonal trace-free matrix loses at most a factor n in
    # squared norm after the first row is removed.
    for n in range(2,7):
        D=Matrix.eye(n-1)+Matrix.ones(n-1)
        assert max(D.eigenvals())==n
        for j in range(1,n):
            H=Matrix.zeros(n)
            H[0,j]=H[j,0]=1
            assert H.norm()**2==2*H[1:,:].norm()**2
edge_capacity70()

# Amending a torus character, and the two rectangle reflections.
def torus_shear71():
    from sympy import Matrix, diag, sqrt
    d,r,u=symbols("d71 r71 u71",positive=True)
    lower=d**5/(r*u**2)
    assert simplify(sqrt(r)*lower/d**R(7,2)-d**R(3,2)/(sqrt(r)*u**2))==0
    # In the m-sheet cover p_*(t^m)=m. Correct t^m by w^k.
    for m in range(1,6):
        for k in range(-4,5):
            shear=Matrix.eye(4)
            shear[0,3]=k
            assert shear.det()==1
            for a in range(-3,4):
                beta=Matrix([[m,0,0,m*a]])
                assert beta*shear==beta+k*Matrix([[0,0,0,m]])
    # Order: e1,e2,Je1,Je2,w,Jw. Both involutions reverse H
    # and preserve the orientation of H plus one direction in W.
    R1,R2=diag(1,-1,1,-1,-1,-1),diag(-1,1,-1,1,-1,-1)
    for T in [R1,R2]:
        assert T.det()==1 and T[:2,:2].det()==-1
        assert T[:2,:2].det()*T[4,4]==1
    assert R1*R2==diag(-1,-1,-1,-1,1,1)
    assert (R1+Matrix.eye(6))[2,2]==2 and (R2+Matrix.eye(6))[3,3]==2
torus_shear71()

# Defect potential on an edge. P is conjugate to the fourth power.
def late_scale72():
    p,b=R(4,3),R(1,32)
    assert 1/p+R(1,4)==1
    a=b/(2-p)
    c=(1+b)/(3-p)
    assert (2+b)*a<1<(2+b)*c
    assert 0<2-(3+b)*c and 0<1-2*a
    assert (2-p)/b>2 and 1/c>R(3,2)
    d,r,u,s=symbols("d72 r72 u72 s72", positive=True)
    for k in [0,1]:
        volume=d**(4+k)/(r*u*s**k)
        cost=r*(d/r)**b*volume/d**4
        assert simplify(cost-d**(b+k)/(r**b*u*s**k))==0
        weight=(r/d)**p*volume/d**2
        assert simplify(weight*r*u-r**p*d**(2-p+k)/s**k)==0
    # For p=2 the same last power of s is negative.
    assert 2-(3+b)*(1+b)/(3-2)<0
late_scale72()

# The quotient distance, defect at a fixed point and the two
# restrictions to a torus at positive and negative height.
def edge_slice73():
    from sympy import Matrix
    for m,n in [(1,2),(3,4),(4,3),(7,1)]:
        for x,y in [(R(3,5),R(4,5)),(0,1),(R(8,17),R(15,17))]:
            h=Matrix([m,0])
            w=n*Matrix([x,y])
            B=h*h.T/m-w*w.T/n
            assert (h-w).norm()**2<=B.norm()**2<=2*(h-w).norm()**2
    for q in [1,2]:
        assert 2**q*2**(2-q)==4
    assert (-Matrix.eye(2)).det()==1
    assert R(1,2)<R(3,4)<1
edge_slice73()

# Rectangular primitive, the norm of a harmonic projection,
# and the unitary change of the third direction.
def regular_tube74():
    from sympy import I, Matrix, sin, cos, pi
    r,u,s,v=symbols("r74 u74 s74 v74",positive=True)
    ps=s**4/(r*u)
    mass=s**2/r**2
    assert simplify(s**2*mass/ps-u/r)==0
    assert simplify(s**4*mass/(s**2*r*u*ps)-1/r**2)==0
    V=r*u*s*v
    assert simplify(V*s**2*mass/s**6-(u/r)*(v/s))==0
    z,t=symbols("z74 t74",real=True)
    for m,n in [(0,2),(1,0),(1,3),(2,-1)]:
        k=cos(2*pi*(m*z/r+n*t/u))+sin(2*pi*(m*z/r+n*t/u))
        mean=integrate(k,(z,0,r))/r
        a=-integrate(mean,(t,0,t))
        b=integrate(k-mean,(z,0,z))
        assert simplify(diff(b,z)-diff(a,t)-k)==0
        assert simplify(b.subs(z,r))==0 and simplify(a.subs(t,u))==0
    for sign in [1,-1]:
        ref=Matrix.diag(1,sign,sign)
        assert ref.det()==1 and (ref*Matrix.diag(1,1,I)).det()==I
regular_tube74()

# Cutting the band in dimension four. Anti-invariance of an integer
# modulo the third Euler number, and the period area exponent.
def band_period75():
    from sympy import Matrix
    assert (-Matrix.eye(2)).det()==1
    for p in range(1,50):
        for q in range(p):
            if (-q)%p==q:
                assert (2*q)%p==0
                assert q==0 or (p%2==0 and 2*q==p)
    z,x,d=symbols("z75 x75 d75",positive=True)
    assert simplify(d**(-2)*(z**2/d**2)**R(1,256)
                    -(z/d**257)**R(1,128))==0
    assert simplify(d**3/(z*x)*(z*x*d)*d**(-2)-d**2)==0
band_period75()

# The same hole estimates when the odd normal is defined on a much
# larger region, and the signed change of the second circle.
def long_band76():
    from sympy import Matrix
    p,b=R(4,3),R(1,32)
    n,m=(2-p)/b,(3-p)/(1+b)
    assert n>2 and m>R(3,2)
    assert (1+b)*n>2+R(1,8) and (2+b)*m>3+R(1,8)
    assert (2+b)/n<1<(2+b)/m and 2>(3+b)/m
    assert 1+b>(2+R(1,8))/n and 2+b>(3+R(1,8))/m
    r,u=symbols("r76 u76", positive=True)
    assert simplify((r**b*u)**n/(r**R(1,8)*u**2)
                    -r**(b*n-R(1,8))*u**(n-2))==0
    for k in range(-6,7):
        shear=Matrix([[1,0],[k,1]])
        assert shear.det()==1
        assert (-shear).det()==1
    glide=Matrix.diag(1,-1,-1,-1,1)
    assert glide**2==Matrix.eye(5)
    assert glide.det()==-1
long_band76()

# Five coordinates over the third circle. Check the packing exponent,
# the two coarea normalizations, and signs in the transition correction.
def common_fiber77():
    from sympy import sqrt
    r,u,s,v,t,d=symbols("r77 u77 s77 v77 t77 d77",positive=True)
    prof=t**5/(r*u*s)
    budget=sqrt(r*u)*sqrt(t/s)*prof/t**4
    assert simplify(budget-(t/s)**R(3,2)/sqrt(r*u))==0
    V=r*u*s*v
    assert simplify(V*s/(v*d)/s/(d*r*u*s)-1/d**2)==0
    assert simplify(V*s/d/s/d/V-1/d**2)==0
    from itertools import combinations
    c={(a,b):symbols("c77_%s%s"%(a,b)) for a,b in combinations(range(4),2)}
    c.update({(b,a):-x for (a,b),x in c.items()})
    def E(a,b,j):
        return c[a,b]+c[b,j]+c[j,a]
    assert simplify(E(0,1,3)+E(1,2,3)+E(2,0,3)-E(0,1,2))==0
common_fiber77()

# Reading the mixed number using angular forms on the same level.
# Interpolate only shears permitted by the estimates.
def angular_change78():
    from sympy import Matrix
    a,b=symbols("a78 b78", positive=True)
    for j in range(-7,8):
        for m,n in [(j,0),(0,j)]:
            T=Matrix([[1,m],[n,1]])
            assert T.det()==1
            L=Matrix.diag(a,b)
            assert (L*T*L.inv()).det()==1
        for x in range(-12,13):
            for y in range(-12,13):
                if abs(j*y)*4<=abs(x):
                    assert (x==y*j==0) or x*(x+j*y)>0
    edge1=Matrix.diag(1,-1,1,-1,-1,-1)
    edge2=Matrix.diag(-1,1,-1,-1,1,-1)
    for M in [edge1,edge2]:
        assert M.det()==1
    assert edge1[:3,:3].det()==-1
    assert edge2[:4,:4].det()==-1
angular_change78()

# The common slice must lie well inside the harmonic ball. Covering
# the interior by tubes and measuring their exceptional sets.
def common_level79():
    assert 2**2+(10-R(1,2))**2<R(98,10)**2
    assert R(98,10)<R(99,10)<10
    assert 1<R(6,5)<R(5,4)<2
    assert R(3,4)<R(4,5)<1<2<R(11,5)<R(9,4)
    d,r,u,s,e=symbols("d79 r79 u79 s79 e79", positive=True)
    assert simplify(r**(-2)*(r/u)**2*(e*u**2)-e)==0
    assert simplify((2*s)*(d**2*e/(d/4))/(s/2)-16*d*e)==0
    from sympy import Matrix
    for m in range(-12,13):
        T=Matrix([[1,m],[0,1]])
        assert T.det()==1
        assert T*Matrix([1,0])==Matrix([1,0])
common_level79()

def frame_derivative80():
    # Rank-one symbol in the local tensor estimate, one target component.
    for n in (2,3,4,6):
        b=symbols("b80_0:"+str(n))
        a=symbols("a80_0:"+str(n))
        wedge=sum((b[j]*a[k]-b[k]*a[j])**2 for j,k in combinations(range(n),2))
        contraction=sum(b[j]*a[j] for j in range(n))
        assert expand(wedge+contraction**2-sum(t*t for t in a)*sum(t*t for t in b))==0
    # P <= C(1+E+E^(2/3) A^(1/3)); the powers after dividing by A.
    assert R(2,3)+R(1,3)==1
    assert (1+R(1,3))/2-1==-R(1,3)
    assert R(3,4)*2==R(3,2) and -R(3,4)+R(1,4)*3==0
    from sympy import Matrix, eye
    g=Matrix([[0,-1,0],[1,0,0],[0,0,1]])
    h=Matrix([[1,0,0],[0,0,-1],[0,1,0]])
    assert g*h!=h*g
    x,y,z=[Matrix(symbols(name+"_0:3")) for name in ("x80","y80","z80")]
    for k in [g,h,g*h,h*g]:
        assert k.T*k==eye(3)
        assert x+k*y-x==k*y
        assert (x-k*y)+k*y==x
        assert ((x+k*y)+k*g*z)-(x+k*(y+g*z))==Matrix.zeros(3,1)
frame_derivative80()

def first_compact_factor81():
    from sympy import Matrix, eye
    # Finite rotations of two-dimensional lattices and stabilizer counts.
    for order,g,signature in [
        (2,-eye(2),(2,2,2,2)),
        (3,Matrix([[0,-1],[1,-1]]),(3,3,3)),
        (4,Matrix([[0,-1],[1,0]]),(2,4,4)),
        (6,Matrix([[0,-1],[1,1]]),(2,3,6))
    ]:
        assert g.det()==1 and g**order==eye(2)
        assert sum(1-R(1,m) for m in signature)==2
        for j in range(1,order):
            A=g**j
            assert A!=eye(2)
            assert (eye(2)-A).det()==2-A.trace()
            assert (eye(2)-A).det()==sum(order//m for m in signature if (m*j)%order==0)
    # The two real components of dz2 wedge dz3 have no nonzero degenerate combination.
    x,y=symbols("x81 y81", real=True)
    M=Matrix([[0,0,x,y],[0,0,y,-x],[-x,-y,0,0],[-y,x,0,0]])
    assert expand(M.det()-(x**2+y**2)**2)==0
    # Ratios of the period and length bounds after cutting by height.
    r,V,a=symbols("r81 V81 a81", positive=True)
    xi=V**R(1,2)*r**-2
    assert simplify(r**-6*V*r*r-xi**2)==0
    assert simplify((a*r)*r**-3*V**R(1,2)/xi-a)==0
    assert simplify(xi**2-r*(V/r**5))==0
    assert R(-6,5)+1<0
first_compact_factor81()

def interval_transfer82():
    # At a height cut, omitting one earlier period saves that one length.
    r,u,s,t,v,D=symbols("r82 u82 s82 t82 v82 D82", positive=True)
    V=r*u*s*t*v
    assert simplify((r*s)**5/V**2-r**3/(u**2*s)*(s**2/(t*v))**2)==0
    assert simplify((r*u*s)**5/V**3-r**2*u**2/s**4*(s**2/(t*v))**3)==0
    assert simplify(V/(r*u)**2-u**2/r*(s*t*v/u**3))==0
    assert simplify(V/(u*s)**2-r*t*v/(u*s))==0
    assert simplify(V/(r*s)**2-u*t*v/(r*s))==0
    assert simplify((D**-6)**R(1,10)-D**-R(3,5))==0
    assert simplify(D**12*(D**-6)**R(9,5)-D**R(6,5))==0
    # The nested stopping radii and the small closing arc in dimension six.
    assert 3-R(3,4)-(1+R(1,4))==1
    assert 1-6*R(1,12)==R(1,2)
    # Unscaled block product and the harmonic projection.
    for q,b,d in ((2,1,0),(2,2,1),(3,0,0),(3,1,1),(4,0,1)):
        assert q-d+b==3
        for L in ([1] if not d else [r,u]):
            P=r**(q-1)
            assert simplify((s**q/P)*(L/s)**d/s**3-L/(P*s**b))==0
interval_transfer82()


def transverse_period83():
    from sympy import Matrix
    c,s,x,y=symbols("c83 s83 x83 y83", real=True)
    # A = span(X_1, c Y_1 + s X_2),  c^2+s^2=1, C=A^perp.
    J=Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
    A=Matrix([[1,0],[0,c],[0,s],[0,0]])
    C=Matrix([[0,0],[-s,0],[c,0],[0,1]])
    beta=J*C*Matrix([x,y])
    assert C.T*beta==Matrix([-c*y,c*x])
    B=Matrix([[0,0,1,0],[0,0,0,-1],[-1,0,0,0],[0,1,0,0]])
    D=Matrix([[0,0,0,1],[0,0,1,0],[0,-1,0,0],[-1,0,0,0]])
    det=Matrix.hstack(A.T*B*beta,A.T*D*beta).det()
    assert expand(det-c*(y**2+(c**2+s**2)*x**2))==0
    # Two directions are retained throughout the dyadic comparison.
    r,u,t,v,L=symbols("r83 u83 t83 v83 L83", positive=True)
    for p in (3,4):
        a=1-R(2,p)
        assert a>0 and p*a==p-2
    mass=r*(L/r)*(s/r)*(t/r)**2/(r*u*s/r**3)
    assert simplify(mass-L*t**2/(r*u))==0
    eta2=(r*u*s*t*v)*(mass/t**3)**2
    assert simplify(eta2-(r*s/u)*(L/r)**2*(v/t))==0
transverse_period83()


def twist_heat84():
    from sympy import Matrix, eye, ones, I
    # Orthogonal realization of the sum-zero representation plus one scalar.
    for n in (1,2,3,4,6):
        pi=ones(n,n)/n
        U=(eye(n)-pi).col_join(ones(1,n)*R(1,n)**R(1,2))
        assert U.T*U==eye(n)
        assert U[:n,:]*ones(n,1)==Matrix.zeros(n,1)
        for g in range(n):
            P=Matrix(n,n,lambda i,j:int((i-j-g)%n==0))
            assert U*P==P.row_join(Matrix.zeros(n,1)).col_join(
                Matrix([[0]*n+[1]]))*U
        for k in range(1,n+1):
            if n%k==0:
                assert k*sum(1 for _ in range(0,n,k))==n
    # Gauge and Gaussian for a visible or a suppressed coordinate.
    x,t,m,a=symbols("x84 t84 m84 a84",real=True)
    from sympy import exp
    u=exp(I*m*x-(m+a)**2*t)
    assert simplify(diff(u,t)-diff(u,x,2)-2*I*a*diff(u,x)+a*a*u)==0
    assert simplify(u.subs(m,0)-exp(-t*a*a))==0
    # Holder exponents needed at the insertion site.
    for q in ((3,3,3),(3,R(3,2)),(R(3,2),3)):
        assert sum(R(1)/p for p in q)==1
    assert integrate(t**-R(1,2),(t,0,R(1,2)))**2==2
twist_heat84()


def cones_and_interval85():
    # The short-scale price in a slab and the mass ratio at the axis.
    for q in (2,3):
        assert 1-R(q-1,3)>=R(1,3)
        assert q+(1-q)==1 and q>1
    for n in (2,3,4,6):
        rho=(R(1,n)+R(1,n-1))/2
        assert R(1,n)<rho<R(1,n-1)
        for d in range(1,n+1):
            if n%d==0:
                assert (R(1,d)<rho)==(d==n)
    # The annular overlaps lie away from the fixed slice.
    assert R(99,200)-R(12,100)>R(37,100)
    assert R(37,100)-R(4,100)>R(25,100)
    assert R(11,100)<R(15,100)<R(99,200)-R(2,10)
    # Invariant circle and anti-invariant two-forms.
    for s in (-1,1):
        assert s*(1+s)==1+s
        assert s*s==1
    r,u,S,V=symbols("r85 u85 S85 V85",positive=True)
    assert simplify((r*S)**2*V/(r*S)**6-V/(r*S)**4)==0
    assert simplify((r*S)*V**R(1,2)/(r*S)**3-V**R(1,2)/(r*S)**2)==0
    assert simplify(V/(r*S)**4-r*(V/(r*u**4)).subs(u,r*S))==0
cones_and_interval85()


def cut_cocycle86():
    # M_l(g_ab)-M_j(g_ab)=-I_a;jl+I_b;jl and I_a;jl=I_a;0l-I_a;0j.
    u=symbols("u86:95")
    U=lambda a,j:u[3*a+j]
    m01,m12,n=symbols("s86 s87 n86")
    mean={(0,1):m01,(1,2):m12,(2,0):n-m01-m12}
    def cap_constant(a,b,l):
        m=mean[a,b]-U(a,l)+U(a,0)+U(b,l)-U(b,0)
        return expand(m+U(a,l)-U(a,a)-U(b,l)+U(b,b))
    for a,b in mean:
        assert len({cap_constant(a,b,l) for l in range(3)})==1
    assert expand(sum(cap_constant(a,b,a) for a,b in mean)-n)==0
    # e,Je and four real directions in L. Theta has exactly one e or Je slot.
    for phi in product((0,1),(2,3),(4,5)):
        for w in range(2,6):
            assert len(set((0,1,w)+phi))<6
    # Number of balls in the slab and their cost.
    B,C=symbols("B86 C86",positive=True)
    assert simplify((B/C**2)*(C**3/B)-C)==0
    assert 221+65*R(22,7)<500
    assert 6*(10**4+2)<10**5
cut_cocycle86()


def long_axis87():
    from sympy import Matrix
    # Tail on the sign-ambiguous set and local heat smoothing.
    assert R(1,3)+R(2,3)==1
    for n in range(1,10):
        assert 1-R(n+1,2)*R(1,n+1)==R(1,2)
    # Product of the two affine involutions and the transverse coordinate.
    x,y,d,v=symbols("x87 y87 d87 v87",real=True)
    p=Matrix([x,y])
    shift=Matrix([2*d,2*v])
    def reflect_right(t):
        return shift-t
    tau=Matrix([[-v/d,1]])
    assert reflect_right(-p)==p+shift
    assert tau*shift==Matrix([0])
    assert simplify(tau*reflect_right(p)+tau*p)==Matrix([0])
    # Triangle of a potential third direction and the opposed periods.
    a,b,c,h=symbols("a87 b87 c87 h87",real=True)
    # z=X_1, z'=aY_1+bX_2, t=c(-bY_1+aX_2)+hY_2.
    # The three complex values have real and imaginary rows as follows.
    M=Matrix([[b,a*c,-a*h],[0,h,(a*a+b*b)*c]])
    minors=[M[:,[j,k]].det() for j,k in ((0,1),(0,2),(1,2))]
    assert expand(minors[0]-b*h)==0
    assert expand(minors[1]-b*(a*a+b*b)*c)==0
    assert expand(minors[2]-a*((a*a+b*b)*c*c+h*h))==0
    # Conversion from height-mass to the third Hodge norm.
    r,u,s,V=symbols("r87 u87 s87 V87",positive=True)
    B=u/r
    C=s/r
    assert simplify(C**-1*C**3/B-C**2/B)==0
    assert simplify(r*C**2/B-s**2/u)==0
    assert simplify(V**R(1,2)/s**3*(s**2/u)-V**R(1,2)/(u*s))==0
long_axis87()


def fourth_pair88():
    from sympy import Matrix
    # Tube profile in r-units, including the scale loss in the slicing argument.
    r,u,s,t,v,a=symbols("r88 u88 s88 t88 v88 a88",positive=True)
    B,C,T=u/r,s/r,t/r
    ball=a**4/(B*C)
    assert simplify(a**3*a**R(3,2)*C**R(1,2)/(B*ball)
                    -C**R(3,2)*a**R(1,2))==0
    assert simplify(C/T**2*(T**4/(B*C))-T**2/B)==0
    assert simplify(r*T**2/B-t**2/u)==0
    V=r*u*s*t*v
    for L in (r,u):
        assert simplify(V**R(1,2)*t**-3*t**2/L-V**R(1,2)/(L*t))==0
    assert simplify(V/(u*t)**2-r*(s/u)*(v/t))==0
    # The columns are the two transverse periods for the same last character.
    x,y=symbols("x88 y88",real=True)
    assert expand(Matrix([[x,-y],[y,x]]).det()-x*x-y*y)==0
    D,c,d=symbols("D88 c88 d88",positive=True)
    A=(r*D)**4*c/d**R(1,3)
    assert simplify(A**3*d-(r*D)**12*c**3)==0
    assert simplify((V/r**5)/(V*D**5)-(r*D)**-5)==0
fourth_pair88()


def jet_weight89():
    from sympy import Matrix, eye
    # Normalize (1,T) before differentiating either of the two Hessians.
    # Verify the squared norm and radial coercivity by a polynomial identity.
    x,y,z,u,v,w=symbols("x89 y89 z89 u89 v89 w89",real=True)
    T=Matrix([x,y,z])
    U=Matrix([u,v,w])
    q=1+T.dot(T)
    p=T.dot(U)
    W2q=expand(U.dot(U)*q-p**2)
    grad=q*U-p*T
    assert expand(p**2+grad.dot(grad)-q*W2q)==0
    Z=T.cross(U)
    assert expand(W2q-U.dot(U)-Z.dot(Z))==0
    # Rank-one jet after dropping the known tangential direction.
    A,B,D,E=symbols("A89 B89 D89 E89")
    W=Matrix([[A,B],[B,D]])
    e=Matrix([1,0])
    R0=eye(2)-e*e.T
    t=W.trace()+E-(e.T*W*e)[0]
    assert R0*W*R0+t*e*e.T-t*eye(2)==-E*R0
    # Heat-gradient truncation and dimension of the exceptional set.
    assert (1-R(2,3))*3==1
    assert R(3,4)+R(1,4)==1 and R(3,4)*2==R(3,2)
jet_weight89()


def critical_cubic90():
    from sympy import Matrix
    # Trace-free symmetric cubic on a three-plane, parametrized by seven entries.
    a,b,c,d,e,f,g=symbols("a90 b90 c90 d90 e90 f90 g90")
    L=[Matrix([[a,b,c],[b,d,e],[c,e,-a-d]]),
       Matrix([[b,d,e],[d,f,g],[e,g,-b-f]]),
       Matrix([[c,e,-a-d],[e,g,-b-f],[-a-d,-b-f,-c-g]])]
    for j,k,l in product(range(3),repeat=3):
        assert L[j][k,l]==L[k][l,j]
    n2=lambda M: (M.T*M).trace()
    assert all(M.trace()==0 for M in L)
    left=right=0
    for j,k in product(range(3),repeat=2):
        M=L[j]*L[k]
        B=M-M.T
        assert expand(-2*(B.T*M).trace()+n2(B))==0
        Lc=sum((L[s][j,k]*L[s] for s in range(3)),Matrix.zeros(3))
        left+=n2(Lc)
        right+=M.trace()**2
    assert expand(left-right)==0
    # Holder exponents in the source term, and summability at p=3/2.
    assert R(2,3)+R(1,4)+R(1,12)==1
    assert 1-R(4,3)+R(2,4)>0
    # One interior cone of angle 2pi/n and one corner of angle pi/m.
    assert {(n,m) for n,m in product(range(2,5),repeat=2)
            if 2*(1-R(1,n))+1-R(1,m)==2}=={(4,2),(3,3)}
    # Triangles. For an ordered triple i<=j<=k the first two are bounded.
    triples=set()
    for i in range(2,4):
        for j in range(i,int(2/(1-R(1,i)))+1):
            w=1-R(1,i)-R(1,j)
            if w>0 and 1/w>=j and (1/w).is_integer:
                triples.add((i,j,int(1/w)))
    assert triples=={(2,3,6),(2,4,4),(3,3,3)}
critical_cubic90()

def critical_edge91():
    from sympy import Matrix, eye
    # With two slots the vector is unchanged by a change of local frame.
    a,b=symbols("a91 b91")
    for h in [1,-1]:
        vals=[a,b] if h==1 else [b,a]
        assert expand(h*(vals[0]-vals[1])-(a-b))==0
    assert 2*(1-R(1,3))>1
    # A square lattice seen along a diagonal realizes index two.
    T=Matrix([[0,1],[1,0]])
    P=(eye(2)+T)/2
    Q=Matrix.diag(1,0)
    assert P*P==P and Q*Q==Q and P*Q*P==P/2
    assert P*Matrix([1,0])==Matrix([1,1])/2
    assert (2*P).applyfunc(lambda t:int(t))==2*P
    # All angles arising at a non-right corner.
    from sympy import pi, cos
    for m,c in [(3,R(1,4)),(4,R(1,2)),(6,R(3,4))]:
        assert cos(pi/m)**2==c and 0<c<1 and (4*c).is_integer
critical_edge91()

def critical_edge92():
    from sympy import prod
    r,u,s,v,h,a=symbols("r92 u92 s92 v92 h92 a92",positive=True)
    L=(r,u,s,v)
    p=lambda j:a**(2+j)/prod(L[:j])
    V=prod(L)
    # First slice. Second slice down to the last circle.
    assert simplify(a**4/p(1)-r*a)==0
    for j,bound in enumerate([r*a**2/h,r*u*a/h,r*u*s/h],start=1):
        assert simplify(a**5/(h*p(j))-bound)==0
    # Unnormalized square cost has a loss, not a gain, above the last scale.
    assert simplify(a**6/(V*p(3))-a/v)==0
    assert simplify(V*p(4)/a**6-1)==0
    assert simplify((r*u*s/h).subs(h,u)-r*s)==0
    for lengths in [(1,1,1,1),(128,32,8,1),(125,125,125,5),(90,45,1,1)]:
        r0,u0,s0,v0=lengths
        assert prod(lengths)<=r0*u0**3
        for t in lengths:
            mass=t**2*prod(min(1,R(t,w)) for w in lengths)
            assert R(t**6,prod(lengths))/mass>=R(t,v0)
critical_edge92()

def critical_graph93():
    from sympy import Matrix, eye
    # Plane transgression orientation and adjoints used for the flux.
    I=Matrix([[0,-1],[1,0]])
    x,y,a,b=symbols("x93 y93 a93 b93")
    w=Matrix([x,y])
    assert I*w==Matrix([-y,x]) and I.T*I==eye(2)
    B=Matrix([[a,b],[0,0]])*I
    assert expand((B.T*B).trace())==a*a+b*b
    # A balanced graph at the centre of a rectangle.
    verts=[Matrix([0,-b]),Matrix([a,0]),Matrix([0,b]),Matrix([-a,0])]
    coeff=[Matrix([1,0]),Matrix([0,1]),Matrix([-1,0]),Matrix([0,-1])]
    assert sum(coeff,Matrix.zeros(2,1))==Matrix.zeros(2,1)
    assert sum((I*t).dot(A) for t,A in zip(verts,coeff))==2*(a+b)
    # A regular window is injective, even in the presence of a glide.
    assert (1+R(50,10000))**6<R(3,2)
    assert (1+R(1,100*10000))**6<R(3,2)
critical_graph93()

def critical_path94():
    from sympy import Matrix, I
    # U=(e,n,w), JU=(Je,Jn,Jw), normalised complex volume.
    U=Matrix.eye(3)
    x,y,z,a,b=symbols("x94 y94 z94 a94 b94",real=True)
    A=I*Matrix([a,b,0])
    phase=sum(d*Matrix.hstack(U[:,(k+1)%3],U[:,(k+2)%3],A).det()
              for k,d in enumerate([x,y,z]))
    assert expand(phase-I*(x*a+y*b))==0
    flip=Matrix.diag(1,-1,-1)
    assert flip.det()==1 and flip*flip==U
    assert expand((-y)*(-b)-y*b)==0
    r,u,s,v,V=symbols("r94 u94 s94 v94 V94",positive=True)
    coef0=V**R(1,2)/r
    coef1=coef0/u
    assert simplify((coef0*coef1).subs(V,r*u*s*v)-s*v/r)==0
    assert simplify(V**R(1,2)*u**(-3)*u**3/r-coef0)==0
    assert simplify(u**(-3)*(V*u**3/r)**R(1,2)*(u**3/r)**R(1,2)-coef0)==0
critical_path94()

def critical_reflection95():
    from sympy import Matrix, eye
    # On the three visible Euclidean directions the reflection lifts with det+.
    R0=Matrix.diag(1,-1,-1)
    cov=Matrix.diag(1,-1)
    assert R0.det()==1 and R0**2==eye(3)
    assert (1+R(2,10**6))**6/2<R(3,4)
    # Arbitrary choices of the local sign on a leg, followed by its reverse.
    x,y=symbols("x95 y95")
    delta=Matrix([x,y])
    a=Matrix([0,1])
    for n in range(9):
        A=cov**n
        a1=A.inv()*cov*A*a
        assert a1==-a
        assert delta.dot(a)+(-delta).dot(a1)==2*delta.dot(a)
        assert a1-a==-2*a
    # Geometric decay for the line integral ending near the mirror.
    assert R(1,2)*2==1 and 1-R(2,3)==R(1,3)>0
critical_reflection95()

def check_cylinder_character():
    # The two functions descend under (x,y) -> (-x,-y) and x -> x+ell.
    from sympy import atan, cos, sin, pi
    x, y, ell = symbols("x y ell", real=True, positive=True)
    k = 2*pi/ell
    h, b = 2 - 1/(1+y*y), atan(y)
    u, v = h*cos(k*x), b*sin(k*x)
    for f in (u,v):
        assert simplify(f.subs({x:-x, y:-y}) - f) == 0
        assert simplify(f.subs(x,x+ell) - f) == 0
    determinant = diff(u,x)*diff(v,y)-diff(u,y)*diff(v,x)
    expected = -k*(h*sin(k*x)**2/(1+y*y) + 2*y*b*cos(k*x)**2/(1+y*y)**2)
    assert simplify(determinant-expected) == 0
    assert 2-R(1,4)-1-R(1,8) == R(5,8)

check_cylinder_character()

def density_cutoff_exponents():
    # With q > 2 and M = delta^(-q/(q-2)), M^(2-q) delta^(-q) = 1.
    q = symbols("q", positive=True)
    assert simplify((-q/(q-2))*(2-q)-q) == 0
    assert R(5,2)/(R(5,2)-2) == 5
    # Squares of the period scales in units of diameter one.
    t, s, v = symbols("t s v", positive=True)
    V = t*s*v
    assert simplify(V/s**2-t*v/s) == 0
    assert simplify((V/t**2)**3/V - s**2*v**2/t**4) == 0

density_cutoff_exponents()

def fixed_level_powers():
    b, t, s, v, D = symbols("b t s v D", positive=True)
    rho = s/t
    # h^5/M_i(h) on either side of the fifth scale.
    assert simplify(b**5/b**4 - b) == 0
    assert simplify(b**5/(b**4*b/rho) - rho) == 0
    # The threshold v=t*s gives two scale comparisons.
    V = t*s*v
    assert simplify((V/t**2).subs(v,t*s)-s**2) == 0
    assert simplify((V/s**2).subs(v,t*s)-t**2) == 0
    assert simplify((D**R(15,2))**R(1,3)/D**4-D**R(-3,2)) == 0
    assert simplify(D**12*(D**R(-3,2))**3-D**R(15,2)) == 0

fixed_level_powers()

def second_polarization():
    D, t, s, d, n = symbols("D t s d n", positive=True)
    volume = 1/(6*D**6)
    # The class of the diameter-one form and the second angular period.
    assert simplify(s/volume * n/(D**2*d**R(1,3)) - 6*D**4*s*n/d**R(1,3)) == 0
    lower = D**3*n**3/t**3
    assert simplify((t*d**R(1,3)/(D**4*n)).subs(d,lower)-D**(-3)) == 0
    assert simplify((D**12*t**3/(D**3/t**3)).subs(t,D**R(-3,2))-1) == 0
    # The fifth-length tube, in diameter-one units.
    assert simplify((t/s)*(s**4/t)/s**3-1) == 0

second_polarization()

def logarithmic_dimension_drop():
    # Horizontal part of the derivative of w times the line component.
    e, u, z, b, c, q, x, y, a, h = symbols("e u z b c q x y a h")
    J = Matrix([[0,-1],[1,0]])
    E, beta, horizontal = Matrix([e,u]), Matrix([b,c]), Matrix([x,y])
    Bnu = J*(q*beta-z*horizontal)
    assert simplify((z*horizontal-q*beta).dot(E)+Bnu.dot(J*E)) == 0
    # Log mass change in 1D and 2D. The shorter arc can saturate.
    r, L, H, K = symbols("r L H K", positive=True)
    assert simplify(1/(r/r**3)-r**2) == 0
    for short_u, short_one in [(r,1),(r,L),(L,L)]:
        mass_ratio = (r*short_u*H)/(short_one*K)
        assert simplify(H/K/(mass_ratio/r**3)-r**2*short_one/short_u) == 0

logarithmic_dimension_drop()

def mixed_angular_moments():
    from sympy import sqrt
    q, p, b, delta, gamma = symbols("q p b delta gamma", positive=True)
    eigen = [delta+gamma-1, delta, delta+gamma]
    mean = sum(eigen)/3
    norm2 = 3 + sum((1-b*x)**2 for x in eigen)
    assert simplify(norm2-3-3*(1-b*mean)**2-
                    b**2*(R(1,2)+R(2,3)*(gamma-R(1,2))**2)) == 0
    assert simplify(3+b**2/2-(1+b/sqrt(3))**2-(b-sqrt(12))**2/6) == 0
    boundary = 1-sqrt(9-3*q**2/4)
    B = 3/(2+boundary)
    assert simplify(3+(1-B*boundary)**2+B**2*q**2/2-(1+2*B)**2) == 0
    q0 = sqrt(R(48,7))
    assert simplify((q-boundary).subs(q,q0)-sqrt(21)+1) == 0
    assert simplify((q-boundary).diff(q).subs(q,q0)) == 0
    assert simplify((sqrt(12)-(sqrt(12)-1)*p)/(sqrt(12)-1)-
                    (1+1/(sqrt(12)-1)-p)) == 0

mixed_angular_moments()

def alternating_divergence():
    # Columns are derivatives in a pointwise orthonormal horizontal frame.
    w, F, q, g, a, b, z, h, r, s, t = symbols("w F q g a b z h r s t")
    A, B, C, E, I, K, u, p, m = symbols("A B C E I K u p m")
    T = Matrix([r,s,t])
    DT = Matrix([[A,B,C],[B,E,I],[C,I,K]])
    X = Matrix([0,0,1])
    DX = Matrix([[-q,0,a],[0,-q,b],[0,0,0]])
    Z = Matrix([z,h,0])
    DZ = Matrix([[u,p,q*z],[p,g-u,q*h],[q*z,q*h,-a*z-b*h]])
    drift = Matrix([a,b,m])
    sigma, eta = T.dot(X), T.dot(Z)
    ds, de = DT.T*X+DX.T*T, DT.T*Z+DZ.T*T
    W = sigma*Z-eta*X
    DW = Z*ds.T+sigma*DZ-X*de.T-eta*DX
    assert simplify(DW.trace()-sigma*g) == 0
    derived = W*(X-F/w*drift).T+F/w*DW
    assert simplify(derived.trace()+F/w*drift.dot(W)-F/w*sigma*g+eta) == 0
    assert X.dot(W) == -eta
    assert R(12)-3*R(3,2) == R(15,2)

alternating_divergence()

def tilted_squares():
    x,y,a,q,p,r,P,Q,h,k = symbols("x y a q p r P Q h k")
    L = a+q
    R = 1+x*x+y*y
    A, B, C, U = x*x/R, y*y/R, 1/R, y*y/(1+y*y)
    S, V, W = L+k, P+k, -P+k-2*k/(1+y*y)
    mixed = r+2*k*y/(1+y*y)
    assert simplify(V+W-y*(mixed-r)) == 0
    dx = x*(L-P)-2*y*Q-2*p
    dy = y*(L+P)-2*r
    ex = x*(h+Q)-2*y*P+2*r
    ey = y*(h-Q)-2*p
    assert simplify(dx-(x*(S-V)-2*y*Q-2*p)) == 0
    assert simplify(dy-(y*(S-W)-mixed-r)) == 0
    assert simplify(ex-(x*(h+Q)+y*(W-V)+mixed+r)) == 0
    norm_entry = S-V-W+2*x*p+2*y*mixed+x*x*V+2*x*y*Q+y*y*W
    assert simplify((x*dx+y*dy)/R-S+norm_entry/R) == 0
    E = x*x/R**2+A*A/(2+y*y)
    assert simplify(x*x/R**2+A*A/(1+y*y)-A*(1-U)) == 0
    assert simplify(E-A*(1-U)/2-
                    (x*x/(2*R**2)+A*A*y*y/(2*(1+y*y)*(2+y*y)))) == 0
    assert simplify(A+B-A*(1-U)-U) == 0
    # Linear functions at the rank-one projector, using the ambient extensions.
    x1 = x*(x*y/R)+y*(B-A)+y/R
    y1 = -y*(x*y/R)
    assert simplify(x1-y*(1-A)) == 0
    ell1 = (x*x1+y*y1)/R
    assert simplify(ell1-x*y/R**2) == 0
    M0 = y*(y*(C+A)-y/R)/(1+y*y)
    assert simplify(M0-A*U) == 0
    psi = x*y/R
    corr = psi.diff(x)*x1+psi.diff(y)*y1+psi*ell1
    assert simplify(corr-B*(1-2*A)+A*B*C) == 0
    assert simplify(4*M0+corr-U-A*(3*(U-B)+(1-C)*B)) == 0

tilted_squares()

def lost_trace_on_interval():
    # At an endpoint model h = y^a, W = b log y the missing trace is (a-b)/y.
    a, b, x, v = symbols("a b x v", real=True)
    d = a-b
    assert simplify(d*d+b*b*R(1,3)-a-
                    ((d-R(1,2))**2+(b-R(3,2))**2/3-1)) == 0
    assert simplify(d*(d-1)-(d*d+b*b*R(1,3)-a)-(b-b*b*R(1,3))) == 0
    # In the weighted integral estimate, D = L + c + x with x>0
    # makes the defect strictly positive.
    L, c = symbols("L c", positive=True)
    D = L+c+x
    assert simplify(D**2-L*(D+c)-(c+x)**2-L*x) == 0
    assert simplify((v**2+(d-v)**2)-d**2/2-2*(v-d/2)**2) == 0

lost_trace_on_interval()

def cutoff_density_powers():
    b, eta, a, t, D, n, c = symbols("b eta a t D n c", positive=True)
    p1 = 2-eta
    p2 = (2+b+a*b)/(1+b)
    assert simplify(p1-1+eta/2-p1/2) == 0
    assert simplify(p2-1-(a*b+p2)/(2+b)) == 0
    assert simplify(2-p2-b*(1-a)/(1+b)) == 0
    d = 6**3*D**12*t**3*n**3/c**3
    assert simplify(6*D**4*t*n/d**R(1,3)-c) == 0
    assert simplify((D**12/t**3)**R(1,12)*t**R(1,4)-D) == 0

cutoff_density_powers()

def motion_level_powers():
    r, h, t, s, V, M, z, J = symbols("r h t s V M z J", positive=True)
    # L^{3/2} maximal bound and the cut at the square root of the mass h.
    p = R(3,2)
    assert simplify((r**(p-2)*h)**(1/p)-r**R(-1,3)*h**R(2,3)) == 0
    assert simplify((r**R(-1,3)*h**R(2,3)).subs(r,h**R(1,2))-h**R(1,2)) == 0
    assert simplify((t/s)**R(1,3)*t*(s**R(1,2)/t)**R(2,3)-t**R(2,3)) == 0
    assert simplify(t*z*M*(M**2/(t*(z*M)**4))**R(1,2)-t**R(1,2)/z) == 0
    assert simplify(t**(-2)*(t**R(1,2))**2-1/t) == 0
    assert simplify((t**R(1,2)/J)**2*t**(-2)*J-1/(t*J)) == 0
    for n in range(1, 31):
        levels = [R(1, n*4**l) for l in range(1,n+1)]
        assert sum(4**l*h0 for l,h0 in enumerate(levels,1)) == 1

motion_level_powers()

def kahler_hessian_projections():
    # By a unitary change of frame, the normalized (1,0) part of e is (1,0,0).
    from sympy import I, conjugate, sqrt
    x = symbols("x0:12", real=True)
    def norm2(values):
        return expand(sum(y*conjugate(y) for y in values))
    def delta(i,j):
        return R(int(i == j))
    n = range(3)
    z = [R(1),R(0),R(0)]
    a, b, c = (x[i]+I*x[i+1] for i in (2,4,6))
    M = [[x[0],a,b],[conjugate(a),x[1],c],[conjugate(b),conjugate(c),-x[0]-x[1]]]
    def Mproj(i,j,k):
        return (z[i]*M[j][k]+z[j]*M[i][k])/2-(delta(j,k)*M[i][0]+delta(i,k)*M[j][0])/8
    assert all(expand(sum(Mproj(i,j,j) for j in n)) == 0 for i in n)
    mixed = norm2(Mproj(i,j,k) for i,j,k in product(n,repeat=3))
    assert expand(mixed-norm2(M[i][j] for i,j in product(n,repeat=2))/2
                  -R(3,8)*norm2(M[i][0] for i in n)) == 0
    a,b,c,d,e,f = (x[i]+I*x[i+1] for i in range(0,12,2))
    B = [[a,b,c],[b,d,e],[c,e,f]]
    def Hol(i,j,k):
        return (z[i]*B[j][k]+z[j]*B[k][i]+z[k]*B[i][j])/3
    def Anti(i,j,k):
        return z[i]*B[j][k]-(delta(i,j)*B[0][k]+delta(i,k)*B[0][j])/4
    assert all(expand(sum(Anti(j,j,k) for j in n)) == 0 for k in n)
    pure = sum(norm2(P(i,j,k) for i,j,k in product(n,repeat=3))
               for P in (Hol,Anti))/2
    assert expand(pure-R(2,3)*norm2(B[i][j] for i,j in product(n,repeat=2))
                  -R(1,12)*norm2(B[0])) == 0
    # Trace-free symmetric part and cancellation of the radial contribution.
    n = range(6)
    w = [sqrt(R(5,6))]+[-1/sqrt(30)]*5
    def P0(i,j,k):
        return R(4,9)*sum(delta(h,0)*delta(l,m)*(w[l]-w[0]/4)
                          for h,l,m in ((i,j,k),(j,k,i),(k,i,j)))
    assert all(simplify(sum(P0(i,j,j) for j in n)) == 0 for i in n)
    assert simplify(norm2(P0(i,j,k) for i,j,k in product(n,repeat=3))-R(4,3)) == 0
    for i in n:
        dh = sum(P0(i,j,j)*w[j] for j in n)
        assert simplify(dh-delta(i,0)) == 0
        phi = R(2,3)*w[i]*dh-R(3,2)*sum(P0(i,j,j)*w[j]**2 for j in n)
        phi += R(2,3)*sum(a**3 for a in w)*dh
        assert simplify(phi) == 0
    H,K = symbols("H K", positive=True)
    assert simplify((H**R(-2,3)*K)*(H**R(4,3))-H**R(2,3)*K) == 0
    assert simplify(H**R(-8,3)+H**(-4)*H**R(4,3)-2*H**R(-8,3)) == 0

kahler_hessian_projections()

def tensor_kahler_weight():
    from sympy import Matrix
    x, a, h, s = symbols("x a h s", positive=True)
    c = R(5,6)
    beta = R(4,5)
    assert simplify(((1+x)/2+1-x/3)/2-(R(3,4)+x/12)) == 0
    assert R(3,4)+R(1,12) == c
    assert (2-beta)*c == 1
    assert simplify(a**2-2*h*h/c+s*h*h/(c*c)
                    +h*h*(c-s)/(c*c)-(a**2-h*h/c)) == 0
    assert beta*R(7,2) == beta+2
    assert -R(11,8)*beta+2*beta-2 == -R(3,2)
    assert R(1,2)*R(7,2) >= 1
    # Directional derivative of 1-tr((T T^*/H^2)^2).
    z = symbols("z", real=True)
    T = Matrix([[1,2,0,-1,3,1],[0,1,-1,2,1,0],[2,1,0,3,-1,1]])
    P = Matrix([[0,1,-1,2,1,0],[3,-2,1,0,1,0],[1,2,-1,0,0,2]])
    B = T+z*P
    H2 = 1+(B*B.T).trace()
    G = B*B.T/H2
    tr2 = (G*G).trace()
    assert simplify((diff(1-tr2,z)-4*((tr2*B-G*B)*P.T).trace()/H2).subs(z,0)) == 0

tensor_kahler_weight()

def tensor_norm_square_powers():
    for beta, p, factor in [(R(4,5),R(7,5),R(5,6)),(R(2,3),R(4,3),R(3,4))]:
        assert (2-beta)*factor == 1
        assert beta+2 == 2*p
        assert beta/(2+beta)+1/p == 1
        assert beta-1 == (beta-2)/2+beta/2
        assert -2+(2-beta)/2 == -p
        assert 1/p+beta/(beta+2) == 1
        assert 2*p < R(29,10) < 3
    assert -1+3/R(29,10) > 0
    x, z, A = symbols("x z A", positive=True)
    assert simplify(diff((1+x**2)**(R(2,5)),x)-R(4,5)*x*(1+x**2)**R(-3,5)) == 0

tensor_norm_square_powers()

def moving_twist_cut():
    from sympy import Matrix
    beta, p = R(4,5), R(7,5)
    assert 2*p/beta == R(7,2) and 2*p == 2+beta
    assert 2*(beta-1)-R(11,8)*beta == -R(3,2)
    assert 2*(beta-1)+R(3,2) <= 2
    assert 2 < 2*p
    a,b,c,d,x,y,z = symbols("a b c d x y z",real=True)
    D = Matrix([[a,b],[c,d]])
    Q = Matrix([[x,y],[y,z]])
    E = -D-D.T
    U = D*Q**2-Q*D*Q
    J = E*Q**2-Q*E*Q
    assert (U+U.T+J.T-D*Q**2+Q**2*D).expand() == Matrix.zeros(2,2)

moving_twist_cut()

def interval_local_powers():
    p = R(14,5)
    assert 1-2/p == R(2,7) and 1-1/p == R(9,14)
    assert 1-2/p + R(5,7) == 1
    assert p + R(3,2)-4 == R(3,10)
    assert p - 4 == -R(6,5)
    assert 1-p == -R(9,5) and 2-p/2 == R(3,5)
    B,C,a = symbols("B C a",positive=True)
    N = symbols("N",positive=True)
    V = a**4/(B*C)
    first = a**R(3,2)*C**R(1,2)/B
    assert simplify(a**p*first/V-C**R(3,2)*a**R(3,10)) == 0
    assert simplify(a**p*C*(a/C)**N/V-B*C**R(4,5)*(a/C)**(N-R(6,5))) == 0
    assert simplify(a**p*a**N/V-B*C*a**(N-R(6,5))) == 0

interval_local_powers()

def surface_fourth_powers():
    p, q = R(7,5), R(19,14)
    h = 2*p
    assert R(4,3) < q < p and h > 2
    assert 1/h + 1/q > 1 and 1/h + 1/q == R(291,266)
    assert 1-2/p+R(1,2) == R(1,14)
    assert 1-2/q+R(1,2) == R(1,38)
    assert 1/p+R(1,4) == R(27,28)
    assert 1/q+R(1,4) == R(75,76)
    assert 1/p+R(1,4)+R(1,28) == 1
    assert 1-2/h == R(2,7)
    assert h-2 == R(4,5)
    assert R(6,5)-2 == -R(4,5) and h*(1-1/q) == R(14,19)

surface_fourth_powers()

def lower_edge_flux_and_weight():
    h = R(14,5)
    assert 1-1/h == R(9,14)
    assert 2*(1-1/h) == R(9,7) > 1
    assert 1-2/h == R(2,7)
    assert (2-h/2)*R(5,3) == 1
    assert 2*R(5,6) == R(5,3)
    assert 3 > h
    # dyadic moment with radius 2^(-k/2)
    k = symbols("k",integer=True,positive=True)
    assert simplify((2**(-k/2))**(-h)-2**(R(7,5)*k)) == 0

lower_edge_flux_and_weight()

def local_covering_powers():
    # Exponents and ball inclusions for tensor-limits, sections 83--91.
    for p, cut in [(R(14,5),R(5,6)),(R(8,3),R(3,4))]:
        assert 6-p > 2
        assert cut*(4-p) == 1
        j = symbols("j",integer=True,positive=True)
        assert simplify((2**(-j))**(-p)-2**(p*j)) == 0
    assert R(8,3)*R(1,3) == R(8,9) < 1 and R(1,3)>R(1,4)
    assert R(2)/(1-R(1,4)) == R(8,3)
    assert R(8,3)+2 < 5 and 5+6 < 16
    assert 48*R(1,32)+R(1,8) < 16
    assert 1-8*R(1,128)==R(15,16)>R(1,2)
    assert 2+8*R(1,128)<3 and 2*R(1,128)<R(1,32)
    assert R(1,16)*R(1,16)==R(1,256)
    assert R(1,16)*32==2
    # A covering ball at radius 1/16, from the lower bound at 1/2.
    assert R(1,8)**6*16**6 == 2**6

local_covering_powers()

def geodesic_hit_scales():
    # tensor-limits, §§92--100
    b,t,s,l = symbols('b t s l',positive=True)
    profile = [b**3,b**4/t,b**5/(t*s),b**6/(t*s*l)]
    for i,change in enumerate([t,s,l]):
        assert simplify((profile[i+1]-profile[i]).subs(b,change)) == 0
        assert simplify(profile[i]/b-b**(2+i)/[1,t,t*s][i]) == 0
    assert simplify(profile[-1]/b-b**5/(t*s*l)) == 0
    assert simplify(profile[1].subs(b,t)/t) == t**2
    assert R(1,16)/16==R(1,256)
    assert 6-3-1==2 and 6-4-1==1
    # high levels contribute t/J per ball, and each incidence has weight O(t^2)
    J=symbols('J',positive=True)
    assert simplify(t**2/(t/J)-t*J)==0
    assert R(8,3)-2==R(2,3) and R(8,3)/3 < 1

geodesic_hit_scales()

def fifth_loop_length_and_subdivision():
    for p in [1,2]:
        q=R(4,4-p)
        assert p+(p-4)*(q-1) == 0 and (q-1)/q == R(p,4)
        assert 1/q == 1-R(p,4)
    assert max(1-R(m,n) for n in range(1,5) for m in range(1,n+1)) == R(3,4)
    assert R(3,4) < R(7,8) and 3/(1-R(7,8))==24
    assert 2+24 < 100 < 200
    assert R(2**4,2**6)==R(1,4)
    b,t,M=symbols("b t M",positive=True)
    assert simplify(t*(b**4/t)*(M/b+b**(-3))-(M*b**3+b))==0
    assert 3-R(4,3)==R(5,3)
    assert 1+R(1,2)==R(3,2)
    L=symbols("L",positive=True)
    assert simplify(M*(M**(-R(1,3))/L)**3*L**3-1)==0
    assert R(5,2) < 3 and R(5,4) > 1

fifth_loop_length_and_subdivision()

def two_torus_range():
    # tensor-limits, §§112--121. Units suppress bounded positive factors.
    b,h,t,s,l,M,D,C,U=symbols("b h t s l M D C U",positive=True)
    assert simplify(h**4/(h**5/(t*s))/t-s/h)==0
    assert simplify(h**4/(h**4/t)/t-1)==0
    assert simplify(b**(-6)*(t*s*l)*b**4/t-s*l/b**2)==0
    assert simplify(M*((M*U)**(-R(1,3)))**3*U-1)==0
    assert simplify((s**2/l+M*s**4/l).subs({l:D**(-6)/(t*s),M:C/t})
                    - D**6*(t*s**3+C*s**5))==0
    B=D**(-2)*t**(-R(1,5))
    assert simplify(D**6*t*B**3-t**R(2,5))==0
    assert simplify(D**10*t*B**5-1)==0
    assert simplify(D**6*t*B**2-D**2*t**R(3,5))==0
    assert simplify(D**4*B**3*(D**2*t**R(3,5))-1)==0
    assert simplify(B*D**2*t**R(3,5)-t**R(2,5))==0

two_torus_range()

def calibrated_four_slices():
    from sympy import Matrix, sqrt
    # tensor-limits, §§122--136. Unit s on the R^4 factors.
    h,t,s,l,D,d,n,V=symbols("h t s l D d n V",positive=True)
    assert simplify(h**2*h**4/h**5-h)==0
    assert simplify(l**(-6)*(t*s*l)*(s**4/t)*(l/s)**5-1)==0
    assert simplify(s**(-6)*(t*s*l)*s**4/t-l/s)==0
    assert simplify((t/V*n/(D**2*d**R(1,3))).subs(V,1/(6*D**6))
                    -6*D**4*t*n/d**R(1,3))==0
    assert simplify(s**(-4)*(s**4/t)*D**(-6)*sqrt(D**4/s)
                    -D**(-4)/(t*sqrt(s)))==0
    assert simplify((D**(-4)/(t*sqrt(s))).subs(s,D**(-3)*t**(-R(1,2)))
                    -D**(-R(5,2))*t**(-R(3,4)))==0
    assert simplify(sqrt(s*l)*sqrt(l/s)-l)==0
    assert simplify(1/(s**4/t/s)-t/s**3)==0
    # Flat circle coordinates with horizontal shift B
    a,B,p=symbols("a B p",positive=True)
    g=Matrix([[1/p**2+a**2*B**2,-a**2*B],[-a**2*B,a**2]])
    assert simplify(g.det()-a**2/p**2)==0 and simplify(g.inv()[0,0]-p**2)==0
    assert simplify((g*Matrix([1,B]))[1])==0

calibrated_four_slices()

def two_split_su3():
    # split-peaks, §§4--8 and §§10--12.
    from sympy import eye, Matrix
    a,b,c,h,A,q,t,s,l,r,D=symbols("a b c h A q t s l r D",positive=True)
    # The three skew matrices are a quaternionic triple on E-perp.
    M=Matrix([[0,-a,-b,-c],[a,0,-c,b],[b,c,0,-a],[c,-b,a,0]])
    assert M.T+M==M*0
    ll=a*a+b*b+c*c
    assert (M.T*M-ll*eye(4)).applyfunc(simplify)==M*0
    assert simplify(M.det()-ll**2)==0
    assert simplify((M.T*M).trace()-4*ll)==0
    # A=|nabla K|^2, Delta h=2A, |dh|^2=A h.
    def lap_on_h(f):
        return simplify(f.diff(h)*2*A+f.diff(h,2)*A*h)
    from sympy import log
    assert lap_on_h(h**-1)==0
    assert simplify(lap_on_h(-log(h))+A/h)==0
    assert 6-2*2==2 and 12>6 and 2*2-2==2
    assert simplify(D**-2*(r**4/t)/r-D**-2*r**3/t)==0
    assert simplify((D**-2*r**5/(t*s*l)).subs(l,D**-6/(t*s))-D**4*r**5)==0

two_split_su3()

def tubes_on_a_level():
    # split-peaks, §§13--21. Differential of the projection and scalings.
    from sympy import eye, Matrix
    a,b,c,h,t,r,D,R=symbols("a b c h t r D R",positive=True)
    u=Matrix([[a,b,0,c],[0,0,b,0]])
    P=eye(4)-u.T*(u*u.T).inv()*u
    assert (P*P-P).applyfunc(simplify)==P*0
    assert (u*P).applyfunc(simplify)==u*0
    assert simplify(P.trace()-2)==0
    assert simplify((h-1)**2-(1-h)**2)==0
    assert simplify(r**(-6)*(r**2)**2-r**(-2))==0
    upper=lambda b: D**(-2)*b**4/(t*b)
    assert simplify((R*t)**(-2)*upper(R*t)-R*D**(-2))==0
    assert simplify(h**(-2)*upper(h)-D**(-2)*h/t)==0
    assert simplify((5*c*r)**2-25*c*c*r*r)==0

tubes_on_a_level()

def collar_and_intersection():
    # split-peaks, §§22--27. Numerical margins in the collar and index ranges.
    from sympy import Rational as Q
    err=Q(1,100)
    inner=Q(1,40)
    assert inner+err<Q(1,20)+err<Q(1,10)
    assert Q(1,10)+err<Q(1,5)<Q(1,4)-err
    assert Q(3,2)+err<Q(7,4)<2-err
    assert 2*Q(1,4)<1-err-Q(1,4)
    assert Q(-3)+Q(1,4)<Q(-5,2)<-2<-1-Q(1,4)
    # Leray terms in total degree four: q>2 absent, q>0 supported on points.
    assert [(p,4-p) for p in range(5) if
            (p<=3 and p==4) or (p==0 and 0<4-p<=2)]==[]

collar_and_intersection()

def transverse_chern_integral():
    # split-peaks, §§29--37. Flat connection, real norms and rescaling.
    from sympy import eye, Matrix, I, pi, sqrt, Rational as Q
    from itertools import permutations
    U=Matrix([[I,0],[0,-I]])
    V=Matrix([[0,-1],[1,0]])
    A=(U,V,U*V)
    assert all(T.H==-T and T**2==-eye(2) for T in A)
    def sign(p):
        return (-1)**sum(p[j]>p[k] for k in range(len(p)) for j in range(k))
    alt=sum(sign(p)*(A[p[0]]*A[p[1]]*A[p[2]]).trace()
            for p in permutations(range(3)))
    assert alt==-12 and abs(alt*2*pi**2/(24*pi**2))==1
    assert simplify((2*2*8*pi**2)*pi-32*pi**3)==0
    assert all(min(Q(1,g),1-Q(1,g))==Q(1,g) for g in range(2,51))
    assert 4*2**6==2**8 and all(6-k-1>0 for k in range(3))
    D,t,l,r,b,w,F=symbols("D t l r b w F",positive=True)
    assert simplify(sqrt(D**4*(D**-3/sqrt(t))**3)-
                    D**(-Q(5,2))*t**(-Q(3,4)))==0
    assert simplify((r/2)**(-2)*w*(2*r)**6*(F/r**4)-2**8*w*F)==0
    assert simplify((b/r)**4*F-b**(-2)*b**6*F/r**4)==0

transverse_chern_integral()

# Gram matrix in a unitary frame and scaling in split-peaks, Sections 41–47.
def check_transition_plane():
    from sympy import Matrix, symbols, simplify, sqrt, eye, expand
    p, x = symbols("p x", real=True)
    h = sqrt(1-p**2)
    a,b,c,d,e,f = (eye(6)[:, j] for j in range(6))
    gram_frame = Matrix.hstack(a, p*b+h*c, b, -p*a+h*d, h*e, -h*f)
    gram = simplify(gram_frame.T * gram_frame)
    assert expand(gram[:4,:4].charpoly(x).as_expr().subs(
        gram[:4,:4].charpoly(x).gen, x) - ((x-1)**2-p**2)**2) == 0
    assert simplify(gram.det()-(1-p**2)**4) == 0
    r, t, s, ell, lam, delta, nu, b = symbols(
        "r t s ell lam delta nu b", positive=True)
    mass_lower = lam**2 * r**4
    assert simplify(r**2/mass_lower * (r**2 * nu/delta)
                    - nu/(lam**2*delta)) == 0
    assert simplify((t*s*ell)/(t*b**2)/(r/b)**2 - s*ell/r**2) == 0


check_transition_plane()

# The heat trace, the vertical characteristic polynomials and the angles
# in split-peaks, Sections 52–55.
def check_vertical_holonomy():
    from sympy import Symbol, Rational, Matrix, eye, pi, cos, simplify
    x = Symbol("x")
    assert -2/Rational(1,5) == -10
    assert all(6-k < Rational(11, 2) for k in range(1, 7))
    traces = {-2:2, -1:3, 0:4, 1:6, 2:1}
    for tr, n in traces.items():
        rotation = Matrix([[0,-1],[1,tr]]) if n > 2 else (tr//2)*eye(2)
        assert rotation.charpoly(x).as_expr() == x**2-tr*x+1
        assert rotation**n == eye(2)
        assert all(rotation**k != eye(2) for k in range(1,n))
    steps = [j for j in range(1,13)
             if simplify(2*cos(2*pi*Rational(j,12))) in traces]
    assert steps == [2,3,4,6,8,9,10,12]


check_vertical_holonomy()

# Quaternionic two-forms and the trace identity in split-peaks, Sections 57–59.
def check_transverse_three_squares():
    from sympy import Matrix, symbols, eye, zeros, expand
    v = Matrix(symbols("v0:4"))
    w = Matrix(symbols("w0:4"))
    forms = [
        v[0]*w[1]-v[1]*w[0]+v[2]*w[3]-v[3]*w[2],
        v[0]*w[2]-v[2]*w[0]-v[1]*w[3]+v[3]*w[1],
        v[0]*w[3]-v[3]*w[0]+v[1]*w[2]-v[2]*w[1],
    ]
    assert expand(sum(b**2 for b in forms)
                  - v.dot(v)*w.dot(w) + v.dot(w)**2) == 0
    a,b,c,k = symbols("a b c k")
    J = Matrix([[0,-1],[1,0]])
    S = Matrix([[a,b],[b,c]])
    assert (J*S).trace() == 0 and J**2 == -eye(2)
    assert k*J*J - J*(k*J) == zeros(2)


check_transverse_three_squares()

# Entropy drop, SU(2) norm and radial tests in split-peaks, Sections 66–72.
def check_density_in_dimension_five():
    from sympy import Matrix, symbols, eye, expand, simplify
    t, I, A, D = symbols("t I A D", positive=True)
    derivative = 2*I-5/(2*t)-2*t*(A+D**2)+2*D
    square = A-(I+D)/t+5/(4*t**2)
    assert expand(derivative+2*t*(square+D**2)) == 0
    a,b,c = symbols("a b c", real=True)
    S = Matrix([[0,-a,-b,-c], [a,0,-c,b], [b,c,0,-a], [c,-b,a,0]])
    h2 = sum(x**2 for x in S[:,0])
    assert S.T*S == h2*eye(4)
    assert sum(x**2 for x in S[1:,1:]) == 2*h2
    mass = symbols("m0:6", positive=True)
    weights = [4**j/m for j,m in enumerate(mass)]
    total = sum(weights)
    energy = sum(m*(weights[j]/(2**j*total))**2 for j,m in enumerate(mass))
    assert simplify(energy-1/total) == 0


check_density_in_dimension_five()

# Transverse test under a homotopy, and the five-point estimate of Sections 76,81.
def check_transverse_test():
    from sympy import Matrix, symbols, Rational, expand, sqrt
    U, V, A, C = [Matrix(symbols(p+"0:2")) for p in ("u","v","a","c")]
    def wedge(v,w):
        return v[0]*w[1]-v[1]*w[0]
    w,p,q,s,t = symbols("w p q s t")
    dw = p*U+q*V
    derivative = (s*p+t*q)*wedge(U,V) + w*(wedge(A,V)+wedge(U,C))
    assert expand(derivative-wedge(w*A+s*dw,V)-wedge(U,w*C+t*dw)) == 0
    eps = Rational(3,64)
    d, off = Rational(1,10), Rational(7,50)
    assert 2*eps+eps**2 < d
    assert 2*sqrt(2)*eps+eps**2 < off
    assert 4*(2*d+off)/2 < 1-d


check_transverse_test()

# Extraction of the transverse area from three balls in split-peaks, Section 87.
def check_three_ball_combination():
    from sympy import symbols, expand, Rational, sqrt, Matrix
    s,r,k,p,a,b = symbols("s r k p a b", positive=True)
    mass = lambda k: (k*r**2-s**2)**2
    assert expand(mass(1)-2*mass(2)+mass(3)) == 2*r**4
    assert expand((r**6/r**2)*a-r**4*a) == 0
    basis = Matrix([[b,p],[0,a]])
    assert basis.det() == a*b
    assert basis.inv()[1,:] == Matrix([[0,1/a]])
    assert 1-(Rational(1,2))**2 == (sqrt(3)/2)**2


check_three_ball_combination()

# Subdivision constants and the lattice in the common range, Sections 93–100.
def check_local_character_matrices():
    from sympy import Matrix, Rational, symbols
    assert max(1-Rational(1,j) for j in range(1,5)) < Rational(9,10)
    assert Rational(9,10)+Rational(5,100) <= Rational(19,20)
    factor = 1 + 4/(1-Rational(19,20))
    assert factor == 81 and factor/10**4 < Rational(1,20)
    assert factor/10**7 < Rational(1,10**4)
    assert Rational(20*10,10**5) < 1
    k,n = symbols("k n", integer=True)
    w = Matrix([[1,0]])
    for e in (1,-1):
        P = Matrix([[e,0],[k,e]])
        assert P.det() == 1 and w*P == e*w
        assert P**2 == Matrix([[1,0],[2*e*k,1]])
        assert P*Matrix([[1,0],[n,1]]) == Matrix([[e,0],[k+e*n,e]])


check_local_character_matrices()

# Triangle cancellation, symplectic correction and complex pairing, Sections 105–110.
def check_character_correction():
    from sympy import Matrix, symbols, zeros, expand, I
    y,z,p,h,k,g,u,v = symbols("y z p h k g u v")
    # Scalar notation after transport by the integer basis changes.
    cxy = u-h*y
    cyz = v+h*(y-z)-k*z
    cxz = u+v-g-(h+k)*z
    assert expand(cxy+cyz-cxz) == g
    # The mixed components of kappa are free in the contraction identity.
    lam,mu = symbols("l m", real=True)
    C = Matrix(4,2,symbols("c0:8"))
    K = zeros(6)
    K[:4,4:] = C
    K[4:,:4] = -C.T
    K[4,5],K[5,4] = p,-p
    w = Matrix([0,0,0,0,mu,-lam])
    correction = C*Matrix([mu,-lam])
    assert -K*w == (-correction).col_join(Matrix([p*lam,p*mu]))
    a = Matrix([-p,0,0,-1])
    b = Matrix([0,-p,1,0])
    assert a.dot(b) == 0 and a.dot(a) == b.dot(b) == 1+p**2
    assert Matrix([[-p,-I*p,I,-1]]).T == a+I*b


check_character_correction()

# The exponents in the heat estimates on the variable-radius sets.
def check_torus_weight_exponents():
    from sympy import Rational, symbols, simplify
    r,u,q,p,a,w = symbols("r u q p a w", positive=True)
    assert Rational(9,2)-4 == Rational(1,2)
    assert simplify((u/r)**Rational(9,2)*r**4/u**4-(u/r)**Rational(1,2)) == 0
    assert simplify((u/w)**6*w**p-u**6*w**(p-6)) == 0
    assert simplify((u*q)*a/(u*r)**2-q/u*(a/r**2)) == 0
    for j in range(1,100):
        assert Rational(6,6*j+1) < Rational(1,j)


check_torus_weight_exponents()

# Volume growth, the rescaled curvature and the width of a product.
def check_volume_power_for_regularity():
    from sympy import Rational, symbols, simplify
    e,p = symbols("e p", positive=True)
    tau = (1-2/p)/2
    assert simplify(p*(1-tau)-2-(p-2)/2) == 0
    h = Rational(5,12)+e
    v = 1-2*h
    energy = Rational(1,3)-e
    assert simplify(energy-(2+e)*v-(17*e/6+2*e**2)) == 0
    assert simplify((energy-v)/2-(Rational(1,12)+e/2)) == 0
    assert Rational(5,12)*(1+Rational(7,5)) == 1
    for k in range(3,6):
        assert simplify(p*(6-k-tau)-2-(p-2)/2-(5-k)*p) == 0


check_volume_power_for_regularity()

# The cylinder correction and the two lengths of the dual lattice.
def check_two_torus_characters():
    from sympy import Rational, symbols, Matrix, simplify
    a,b,c,u,v,w,p,q,r = symbols("a b c u v w p q r")
    lattice = Matrix([[a,0],[c,b]])
    dual = Matrix([[1/a,0],[-c/(a*b),1/b]])
    assert (dual*lattice).applyfunc(simplify) == Matrix.eye(2)
    assert simplify(dual[1,:].dot(dual[1,:])-(1+c**2/a**2)/b**2) == 0
    # With omega_12 = p, omega_13 = q, omega_23 = r, the vector
    # (u,v,0) is tangent to the first two directions.
    beta = Matrix([-v*p,u*p,u*q+v*r])
    assert simplify(beta.dot(Matrix([r,-q,p]))) == 0
    assert simplify((a*b)/(u*v)/a*u-b/v) == 0
    assert simplify(v*(a*b)/(u*v)/b-a/u) == 0
    assert 64*Rational(1,2000)<Rational(1,10)


check_two_torus_characters()

# The primitive (1,1) star, the scalar curvature and the radial test.
def check_scalar_of_two_levels():
    from sympy import Rational as Q, symbols, Matrix, simplify, eye, zeros, diff
    from itertools import combinations
    J = zeros(6)
    for i in (0,2,4):
        J[i,i+1],J[i+1,i] = -1,1
    omega = -J
    # Project a basis onto the real primitive (1,1) space.
    forms = []
    for i,j in combinations(range(6),2):
        A = zeros(6)
        A[i,j],A[j,i] = 1,-1
        A = (A+J.T*A*J)/2
        A -= omega*(omega.T*A).trace()/6
        forms.append(Matrix(A).reshape(36,1))
        for k,l in combinations(range(6),2):
            p,q,r,s = [h for h in range(6) if h not in (k,l)]
            sign = eye(6)[:,[k,l,p,q,r,s]].det()
            coeff = (A[p,q]*omega[r,s]+A[r,s]*omega[p,q]
                     -A[p,r]*omega[q,s]-A[q,s]*omega[p,r]
                     +A[p,s]*omega[q,r]+A[q,r]*omega[p,s])
            assert sign*A[k,l] == -coeff
    assert Matrix.hstack(*forms).rank() == 8
    K,T,F,U,L = symbols("K T F U L")
    horizontal = 2*K-Q(3,4)*F
    vertical = -U+T
    mixed = -L-T+F/4
    assert horizontal+vertical+2*mixed == 2*K-2*L-U-T-F/4
    assert Q(5,6)*Q(3,2)*Q(16,5) == 4
    assert 1-Q(5,6)-Q(1,12) == Q(1,12)
    assert 4-(Q(16,5)+Q(3,10)) == Q(1,2)
    a,b,c = symbols("a b c", positive=True)
    from sympy import log
    chi = log((a+b)/(a+c))/L
    assert simplify(diff(chi**2,c,2)-2*(1+L*chi)/(L**2*(a+c)**2)) == 0


check_scalar_of_two_levels()

# The power gap needed when the averaging lemma is iterated.
def check_small_period_derivatives():
    from sympy import Rational, ceiling
    for nu in (Rational(1,100),Rational(1,12),Rational(1,8)):
        for loss in range(4):
            for order in range(1,13):
                j = ceiling(2*(order+loss)/nu)
                assert j*nu/2-loss >= order
                assert (j-1)*nu/2-loss < order


check_small_period_derivatives()

# Jacobian of the parametrization of pairs by chords; selected radii.
def check_planar_chords():
    from sympy import symbols, Matrix, cos, sin, trigsimp, Rational as Q
    t,a,b,u = symbols("t a b u", real=True)
    e,n = Matrix([cos(u),sin(u)]), Matrix([-sin(u),cos(u)])
    endpoints = (t*n+a*e).col_join(t*n+b*e)
    jacobian = trigsimp(endpoints.jacobian([t,a,b,u]).det())
    from sympy import integrate, simplify, pi
    assert simplify(jacobian-a+b) == 0
    R,r = symbols("R r", positive=True)
    assert simplify(integrate((2*pi*r),(r,0,R))-pi*R**2) == 0
    assert simplify(integrate((R-r)**2*2*pi*r,(r,0,R))-pi*R**4/6) == 0
    assert Q(1,1000)*20 < Q(1,10)
    assert 1+2*Q(2,3)/(1-Q(2,3)) == 5


check_planar_chords()

# Constants in the positive-curvature estimate and character distortion.
def check_conformal_disk_and_distortion():
    from sympy import symbols, pi, simplify, Matrix, diag
    m,x,y,u,v = symbols("m x y u v", positive=True)
    decay = 4*pi/m
    assert simplify((1+2/(decay-2))/(4*pi) - 1/(4*pi-2*m)) == 0
    # In orthonormal axes the lengths of covectors are scaled by x,y.
    # The fiber area changes by (xy)^(-1); the total length ratio is
    # between 1/x and 1/y when the reference area is the Kahler area.
    z = Matrix([u,v])
    C = diag(x,y)
    ratio = (C*z).dot(C*z)/(z.dot(z)*C.det()**2)
    assert simplify(ratio-(u**2/y**2+v**2/x**2)/(u**2+v**2)) == 0


check_conformal_disk_and_distortion()

# Exponents for the small-ball averages over the values of three coordinates.
def check_three_coordinate_averages():
    from sympy import symbols, simplify, Rational as Q
    h,t,s,b,L,V,Q0 = symbols("h t s b L V Q0", positive=True)
    A = Q0*V/(t*b**2)
    rho = s/b
    assert simplify((V/b**6)/(A*rho**4) - t/(Q0*s**4)) == 0
    assert simplify((V/b**6)/(A*h**4) - t/(Q0*(b*h)**4)) == 0
    assert 2-4+3 == 1 and 2-4+2 == 0
    assert (2-4+3)/Q(4,1) > 0
    assert (Q(1,8)**2+2*Q(1,10)**2) < Q(1,4)**2


check_three_coordinate_averages()

# Short-step overlap and matching a character through its integral periods.
def check_character_grid():
    from sympy import Matrix, Rational as Q, eye, symbols, simplify
    assert Q(128,2000) < Q(1,10)
    assert Q(10,9)*(1+Q(1,10)) < Q(7,4)
    a,b,c,d = symbols("a b c d")
    P = Matrix([[a,b],[c,d]])
    assert P*P.adjugate() == P.det()*eye(2)
    B = Matrix([symbols("xi eta")])
    assert ((B*P)*P.adjugate() - P.det()*B).applyfunc(simplify) == Matrix([[0,0]])


check_character_grid()

# Local strips and integer winding of real lifts around a cycle.
def check_circle_seams():
    from sympy import Rational as Q, symbols, Matrix, simplify
    assert (1+Q(4,100))*Q(64,2000) < 1
    for n in (3,5,11):
        constants = Matrix(symbols("p0:"+str(n)))
        corrected = [c-sum(constants)/n for c in constants]
        assert simplify(sum(corrected)) == 0
        h = [0]
        for c in corrected:
            h.append(h[-1]+c)
        assert simplify(h[n]-h[0]) == 0
        shifts = list(range(-n,0))
        # Given h_next-h_current = g + shift, the accumulated lift
        # subtracts the shifts, and its winding is minus their sum.
        changes = [constants[(j+1)%n]-constants[j]-shifts[j] for j in range(n)]
        assert simplify(sum(changes)+sum(shifts)) == 0


check_circle_seams()

# Coarea normalization for one coordinate and the local lemma constant.
def check_changing_one_coordinate():
    from sympy import symbols, simplify
    b,V,Q,L,rho,B = symbols("b V Q L rho B", positive=True)
    t,s = b*B,b*rho
    A = Q*V/(t*b**2)
    assert simplify(s*b**3*A/(rho*V)*B*L - b*Q*L) == 0
    assert simplify(t*b**3*A/V - b*Q) == 0
    assert simplify(t*b**2*A/V - Q) == 0
    x,y,z = symbols("x y z")
    assert simplify((x-y)+(y-z)-(x-z)) == 0
    l,k0,k1 = symbols("l k0 k1")
    assert simplify((l-k0)+k1-l-(k1-k0)) == 0
    D = symbols("D", nonnegative=True)
    p = 1/(2*(D+1))
    assert simplify(p*(1-D*p)-1/(4*(D+1))-p**2) == 0


check_changing_one_coordinate()

# Three successive replacements, common orientation and volume scale.
def check_adding_the_three_moves():
    from sympy import Matrix, symbols, eye, Rational as Q, simplify
    minus,plus,d = [Matrix(symbols(name+"0:3")) for name in ("m","p","d")]
    eta = Matrix([symbols("e0:3")])
    current = minus.copy()
    total = 0
    for j in range(3):
        cycle = eye(3)[:,[(j+1)%3,(j+2)%3,j]]
        assert cycle.det() == 1
        current[j] = plus[j]+d[j]
        total += (eta*cycle)[2]*(current[j]-minus[j])
    assert simplify(total-(eta*(d+plus-minus))[0]) == 0
    t,s,l = symbols("t s l", positive=True)
    assert simplify((t*s*l)/s**2-t*l/s) == 0
    assert Q(1,128)/2 == Q(1,256)
    assert (1+Q(1,256))-1 > 0


check_adding_the_three_moves()

# Two horizontal and up to two angular directions over a surface.
def check_surface_motions():
    from sympy import I, Matrix, symbols, simplify, im
    x,y,d,c,t,w,e = symbols("x y d c t w e", real=True)
    a,h,b,k = symbols("a h b k", real=True)
    X = Matrix([x,y])
    A,B = Matrix([a,h]),Matrix([b,k])
    L = Matrix([I*a,I*h,d])
    M = Matrix([I*b,I*k,c])
    RX = Matrix([-y,x,0])
    omega = Matrix.hstack(RX,L,M).det()
    assert simplify(omega-I*X.dot(d*B-c*A)) == 0
    assert simplify(im(omega+t*c)-X.dot(d*B-c*A)) == 0
    assert simplify(w*(d*(M+e*L)-(c+e*d)*L)-w*(d*M-c*L)) == Matrix.zeros(3,1)
    # Orientation reversal changes the signed column and the phase axis.
    assert ((-d)*B-(-c)*A) == -(d*B-c*A)
    # Twice the relative filling contributed by the angular triangle.
    for i in range(-4,5):
        for j in range(-4,5):
            assert (2*(i*k-j*b)/2).expand() == i*k-j*b
    r,u,s,v = symbols("r u s v", positive=True)
    V = r*u*s*v
    assert simplify((r*u)*r**2/r**3-u) == 0
    assert simplify((r*u)*(u**3/r)/u**3-u) == 0
    for ref in [r,u]:
        assert simplify(V/(ref*r*u)-s*v/ref) == 0


check_surface_motions()

# Surface characters §§14–20. The shift by the trace in dimension six,
# the two half-Hessian squares, and the orientation-independent rotation.
def check_surface_trace_estimates():
    from sympy import Matrix, sqrt
    a0, u0, d0, t0, s0, x0, z0, y0 = symbols("a0 u0 d0 t0 s0 x0 z0 y0")
    assert expand(2*a0**2 + ((u0+1)/4-1-a0)**2 + 3*((u0+1)/4-a0)**2
                  - (2*a0**2 + R(3,4) + (u0-4*a0)**2/4)) == 0
    beta = (1+sqrt(6))/4
    c0 = sqrt(R(3,8))
    assert simplify((beta-1-c0)**2+3*(beta-c0)**2+2*c0**2-(2*c0)**2)==0
    assert simplify(2/(2*c0-c0)-sqrt(R(32,3))) == 0
    assert expand((s0-2*t0)**2/2 + 4*t0**2
                  - (6*(t0-s0/6)**2+s0**2/3)) == 0
    assert R(1,4)+sqrt((R(1,2)+R(1,6))*R(2,3))/2 == R(7,12)
    assert [2/(L-c) for c, L in ((R(-1,6),R(1,3)), (R(-1,12),R(7,12)),
                                   (R(1,12),R(7,12)))] == [4, 3, 4]
    rotation = Matrix([[0,-1],[1,0]])
    form = Matrix([[x0,y0],[y0,z0]])
    assert rotation*form*rotation.T + form == Matrix.eye(2)*form.trace()
    assert rotation*(-rotation) == Matrix.eye(2)
    assert 2-R(3,2) == R(1,2) and 2-R(4,3)==R(2,3)
check_surface_trace_estimates()

# Surface characters §§21–30. Integrated Bochner, the three exponent
# intervals, and the resulting exponents for Hausdorff measure.
def check_surface_area_exponents():
    from sympy import sqrt
    t, s, x = symbols("t s x")
    assert expand((s-t)**2/2 + t**2/4-s**2
                  - R(3,4)*((t-2*s/3)**2-R(10,9)*s**2))==0
    assert simplify(6/(sqrt(10)+2) - (sqrt(10)-2)) == 0
    assert sqrt(10)-2>1
    dplus, dminus = R(1,2)-x, -R(1,2)-x
    c = (3-2*x)/5
    f1 = (2*x-R(1,4)+dplus/6)**2-R(1,12)-dplus**2/9
    f2 = (2*x-R(1,4)+dminus/6)**2-R(1,12)-dminus**2/9
    f3 = (2*x+c)**2-(x+c)**2-3*(1-x-c)**2-2*c**2
    assert expand(12*f1-(39*x**2-6*x-1)) == 0
    assert expand(12*f2-x*(39*x-16)) == 0
    assert expand(5*f3-2*(2*x**2+9*x-3)) == 0
    for i,(f,p,delta) in enumerate(((f1,4*sqrt(3)-3,(7-sqrt(3))/8),
                                    (f2,R(39,16),R(7,23)),
                                    (f3,(9+sqrt(105))/6,(19-sqrt(105))/16))):
        assert p>2 and delta>=R(7,23)
        assert simplify(f.subs(x,1/p)) == 0
        assert simplify(diff(f,x).subs(x,1/p))>0 and diff(f,x,2)>0
        assert simplify(2-p/(p-1)-delta)==0
        if i<2:
            assert simplify((2*x-R(1,4)+(dplus,dminus)[i]/6).subs(x,1/p))>0
    assert R(39,16)+1<4
check_surface_area_exponents()

# Surface characters §§33–40. Entries of H on the complex line, traces
# of the two adjoint matrices, and the regularized energy.
def check_surface_defect():
    from sympy import Matrix
    t,p,q,g,b,c,u,v,s,eps,D,F = symbols("t p q g b c u v s eps D F")
    d,f = t-q, t+p
    uv = q-p-2*t
    assert expand(d+f+uv)==0
    assert expand(d**2+f**2+2*g**2-t**2-(t+uv)**2-2*(g**2+p*q))==0
    h1,h2,u1,u2,p1,p2,q1,q2,g1,g2=symbols("h1 h2 u1 u2 p1 p2 q1 q2 g1 g2")
    M1,M2=Matrix(2,2,symbols("A:4")),Matrix(2,2,symbols("B:4"))
    adD=Matrix([[-M1[0,0],-M1[0,1],0,u1],[-M1[1,0],-M1[1,1],0,u2],
                [-g1,-g2,0,b],[-p1,-p2,0,c]])
    adF=Matrix([[-M2[0,0],-M2[0,1],-u1,0],[-M2[1,0],-M2[1,1],-u2,0],
                [-q1,-q2,-b,0],[g1,g2,-c,0]])
    assert expand((adD**2).trace()-(M1**2).trace()+2*(p1*u1+p2*u2)-c*c)==0
    assert expand((adF**2).trace()-(M2**2).trace()-2*(q1*u1+q2*u2)-b*b)==0
    assert expand((s-t)**2/2+t*t-s*s-R(3,2)*((t-s/3)**2-R(4,9)*s**2))==0
    assert 2/(R(2,3)-R(1,3))==6 and 2/(R(2,3)+R(1,3))==2
    a = 1-eps
    assert simplify(D**2-(D-F)**2/a**2+(1/a**2-1)*D**2-(2*D*F-F**2)/a**2)==0
check_surface_defect()

# Surface characters §§41–58. In conformal coordinates, the
# contraction from the two trace-free Hessians and the logarithmic test.
def check_isothermal_cancellation():
    from sympy import Matrix, sqrt
    x,y,u1,u2,h1,h2,w,Q,delta,phi,F1,F2,P,s,t = symbols(
        "x y u1 u2 h1 h2 w Q delta phi F1 F2 P s t")
    M=Matrix([[x,y],[y,-x]])
    assert M*M.T == (x**2+y**2)*Matrix.eye(2)
    U=Matrix([u1,u2])
    H=Matrix([h1,h2])
    Dphi=Matrix([F1,F2])
    G=Q*w
    l=G/(G+delta)
    Deta=(Dphi-phi*l*(U+H))/(G+delta)
    lhs=-G*Deta.dot(U-H)-l*phi*(U.dot(U)+P/Q)
    rhs=-l*Dphi.dot(U-H)-l*phi*((1-l)*U.dot(U)+l*H.dot(H)+P/Q)
    assert simplify(lhs-rhs)==0
    assert expand(s**2+(t-s)**2+t**2-R(3,2)*s**2-2*(t-s/2)**2)==0
    assert 1+R(2,3)==R(5,3)
    assert simplify(2/sqrt(R(2,3))-sqrt(6))==0
check_isothermal_cancellation()

# Surface characters §§59–70. Radial coordinate, area, the
# trace of a lattice automorphism and the projective line test.
def check_disc_angles():
    from sympy import pi, cos, sin, Matrix
    r,a = symbols("r a", positive=True)
    s = r**(1-a)/(1-a)
    assert simplify(s.diff(r)-r**(-a))==0
    assert simplify(((1-a)*s)**2-r**2*r**(-2*a))==0
    assert simplify((pi*(1-a)*s**2).diff(r)-2*pi*r**(1-2*a))==0
    possible = {R(1,6),R(1,4),R(1,3),R(1,2),R(2,3),R(3,4),R(5,6)}
    assert {2*cos(2*pi*q) for q in possible|{0}}==set(range(-2,3))
    assert {q for q in possible if sin(2*pi*q)==0}=={R(1,2)}
    assert {1-q for q in possible}==possible and min(possible)==R(1,6)
    for q in possible:
        c,k=cos(2*pi*q),sin(2*pi*q)
        M=Matrix([[c,-k],[k,c]])
        assert simplify(M.det())==1
        assert simplify(M.trace()**2-4)==-4*k*k
check_disc_angles()


# Surface characters §§71–77. Skew curvature and density power.
def check_surface_lattice_curvature():
    from sympy import Matrix
    b0,b1,b2,b3 = symbols("b0 b1 b2 b3")
    C1=Matrix([[b0,b1],[b1,b2]])
    C2=Matrix([[b1,b2],[b2,b3]])
    rot=Matrix([[0,-1],[1,0]])
    h2 = C1.trace()**2+C2.trace()**2
    c2 = (C1**2+C2**2).trace()
    A=C1*C2-C2*C1
    assert (A-(c2-h2)*rot/2).applyfunc(expand)==Matrix.zeros(2,2)
    assert (A+rot*(C1.det()+C2.det())).applyfunc(expand)==Matrix.zeros(2,2)
    assert expand((c2+2*h2)-(c2-h2)-3*h2)==0
    for j in (2,3):
        N=Matrix(j,j,symbols("n:"+str(j*j)))
        sym=(N+N.T)/2
        skew=(N-N.T)/2
        assert expand((N*N-sym*sym.T+skew*skew.T).trace())==0
check_surface_lattice_curvature()


# Surface characters §§78–84. Directional cancellation,
# the angular mean equation and the dual affine Hessian.
def check_surface_directional_terms():
    from sympy import Matrix
    f,g,p,q,u,v,a,r,x,y,z,t=symbols("f g p q u v a r x y z t")
    D=Matrix([f,g])
    W=Matrix([p,q])
    e=Matrix([u,v])
    J=Matrix.eye(2)
    A=e.dot(e)*D+W.dot(e)*e
    corr=D*W.T+W*D.T-D.dot(W)*J
    assert expand(A.dot(W-2*D)+2*e.dot(e)*D.dot(D)
                  -W.dot(e)**2+e.dot(corr*e))==0
    assert corr.trace().expand()==0
    # g_t=x, g_tt=y, t=-log r
    assert expand(r**2*((y+x)/r**2+(2*a-1)*(-x/r)/r)
                  -(y+2*(1-a)*x))==0
    C1,C2=Matrix([[x,y],[y,z]]),Matrix([[y,z],[z,t]])
    c=[C1,C2]
    H=Matrix([(m.trace()) for m in c])
    B=Matrix(2,2,lambda i,j:(c[i]*c[j]).trace())
    Cw=C1*H[0]+C2*H[1]
    K=(B.trace()-H.dot(H))/2
    assert (B-Cw-K*J).applyfunc(expand)==Matrix.zeros(2,2)
    assert (K*J-B-2*H*H.T+Cw+2*H*H.T).applyfunc(expand)==Matrix.zeros(2,2)
check_surface_directional_terms()


# Surface characters §§85–94. Rank-one images, sharper
# coefficient, radial cutoff, and exponents in the cylindrical estimate.
def check_collar_constants():
    from sympy import Matrix
    a,b,c,d,p,q,x,y,t=symbols("a b c d p q x y t")
    M=Matrix([a,b])*Matrix([[c,d]])
    assert expand((M*M).trace()-M.trace()**2)==0
    assert expand((M*M.T).trace()-M.trace()**2-(a*d-b*c)**2)==0
    rem=a*a+3*b*b+3*c*c+d*d-R(3,4)*((a+c)**2+(b+d)**2)
    assert expand(rem-((a-3*c)**2+(d-3*b)**2)/4)==0
    assert expand(R(7,4)*p+2*(q-p)-R(7,4)*q-(q-p)/4)==0
    cutoff=t**2*(3-2*t)
    assert [cutoff.subs(t,s) for s in [0,1]]==[0,1]
    assert [cutoff.diff(t).subs(t,s) for s in [0,1]]==[0,0]
    assert R(4,3)/2==2-R(4,3)==R(2,3)
    assert 2-2*R(4,3)==-R(2,3)
    B=1+R(7,4)
    assert 1/B==R(4,11) and 1/B**2==R(16,121)
check_collar_constants()


# Surface characters §§95–109. Boundary scales, tangential
# remainder, rescaled area, chart normalization and the cube.
def check_half_plane_scaling():
    from sympy import I, log, limit
    r,s,w,F,b0,b1,b2,b3,z=symbols("r s w F b0 b1 b2 b3 z", positive=True)
    ell=r/s
    assert simplify(r**2*F**2/ell**2-(s*F)**2)==0
    assert simplify(r**2*w*F**2/(w*ell**2)-(s*F)**2)==0
    f=(1+I*r*z/2)/(1-I*r*z/2)
    assert simplify(limit(log(f)/(I*r),r,0)-z)==0
    norm=b0*b0+3*b1*b1+3*b2*b2+b3*b3
    trace=(b0+b2)**2+(b1+b3)**2
    assert expand(trace-norm-2*(b0*b2+b1*b3-b1**2-b2**2))==0
    # The endpoint power profile saturates the limiting inequality.
    W=log(r)/3
    assert simplify(-W.diff(r,2)-3*W.diff(r)**2)==0
    assert R(4,11)<R(1,2)<R(3,4)<1
check_half_plane_scaling()


# Surface characters §§110–125. Directional test, change of area,
# dyadic induction and the two limiting exponents.
def check_half_plane_all_scales():
    from sympy import Function, sqrt
    y,t=symbols("y t",positive=True)
    w=Function("w")(y)
    assert expand((w**3).diff(y,2)-3*w*(w*w.diff(y,2)+2*w.diff(y)**2))==0
    assert simplify(t**2*(1/t-1)**2-(t-1)**2)==0
    beta,eta,delta=R(9,10),R(1,40),R(2,3)
    kappa=(beta*(1-eta)-delta)/2
    assert kappa==R(253,2400)>eta>0
    assert R(4,11)<R(1,2)<delta<beta<1
    assert 2+delta>R(7,3)>2 and R(7,3)+R(1,2)<3
    # Eigenvalues of two vectors with Gram entries close to orthonormal.
    x,z,a=symbols("x z a",real=True)
    g=(1+x)*(1+z)-a*a
    assert expand(g-(1+x+z+x*z-a*a))==0
    assert (1-R(1,4))**2-R(1,4)**2==R(1,2)
    assert 1-R(1,4)-R(1,4)>0
check_half_plane_all_scales()

# Surface characters §§126–139. Weighted directional tests, interpolation
# of the fourth root, dyadic comparison, integrability on a segment.
def check_segment_bounds():
    px,py,wx,wy,a,b,c,d,u,t=symbols("px py wx wy a b c d u t")
    p=R(1,2)
    # a=chi, b=chi', c=zeta, d=zeta_x, u=zeta_y
    left=(px+wx)*(d*a+c*(b*px+p*a*wx))+py*(u*a+c*(b*py+p*a*wy))
    right=c*a*(px*wx+py*wy-2*px*wx+wx**2+t)
    rem=a*(px*d+py*u+wx*d)+c*(a*((p-1)*(px*wx+py*wy)+2*px*wx)+b*px*wx)
    rem-=c*(a*((1-p)*wx**2+t)-b*(px**2+py**2))
    assert expand(left-right-rem)==0
    tau=R(1,1000)
    alpha=R(3,25)
    assert R(1,8)-5*tau/4>alpha
    assert alpha-(R(1,3)+tau)/4>R(1,40)
    assert R(1,4)-tau>alpha and R(1,2)-2*tau>(R(1,3)+tau)/2
    assert (-R(1,2)-4*tau+1-(R(1,3)+tau)/2)/2==R(1,6)-9*tau/4>R(1,7)
    assert 2==R(2,3)*1+R(1,3)*4 and alpha<1
check_segment_bounds()

# Surface characters §§140–151. Relative concavity of the cube and
# the scale comparison at the endpoint 7/3.
def check_critical_rate_on_a_segment():
    tau=R(1,1000)
    p=R(1,2)
    assert p*(1-p+2)/p**2==5
    a,b,c,d,h,j,e,g=symbols("a b c d h j e g")
    # Six derivatives of a power are not needed. This is the second
    # derivative of H^6 with the differentiated error integrated by parts.
    lhs=6*h**5*(g+e)+30*h**4*(d*d-(d-j)**2)
    rhs=(6*h**5*e+30*h**4*d*a)+(6*h**5*g-30*h**4*d*a+60*h**4*d*j-30*h**4*j*j)
    assert expand(lhs-rhs)==0
    assert expand((c-2*b)-(b-2*a)-(2*a+c-3*b))==0
    assert R(1,2)-2*tau-(R(1,3)+tau)>R(1,8)
    assert R(3,25)-(R(1,3)+tau)/4>R(1,40)
    assert R(1,2)-4*tau-R(1,3)>R(1,8)
    assert R(1,2)*(R(1,2)-R(1,3))==R(1,12)
    y=symbols("y",positive=True)
    q=R(1,3)/y
    assert simplify(q.diff(y)+3*q*q)==0
    assert 2+R(1,3)==R(7,3)
check_critical_rate_on_a_segment()

# Surface characters §§152–167. Triangular transformation of the
# character equation, quotient determinants and the induced plane.
def check_boundary_character_equation():
    from sympy import Matrix, zeros
    a,b,c,d,e,f,w,x,y=symbols("a b c d e f w x y",nonzero=True)
    L=Matrix([[a,b,c],[d,-a-e,f],[0,0,-e]])
    S=Matrix([[1,-x*w,-y*w],[0,w,0],[0,0,w]])
    dS=S.diff(w)*w*e+S.diff(x)*b/w+S.diff(y)*c/w
    A=Matrix([w*d,0])
    B=Matrix([[-a,f],[0,0]])
    sig=Matrix([[x,y]])
    p=Matrix([[a]])-sig*A
    reduced=p.row_join(p*sig-sig*B).col_join(A.row_join(A*sig+B))
    assert S.det()==w**2 and expand(reduced.trace())==0
    assert ((dS+S*L)*S.inv()-reduced).applyfunc(simplify)==zeros(3)
    u=Matrix(symbols("u:3"))
    v=Matrix(symbols("v:3"))
    def plane(i,j):
        return (i[2]*j-j[2]*i)[:2,:]
    T=S[:2,:2]
    assert (plane(S*u,S*v)-T*w*plane(u,v)).applyfunc(expand)==zeros(2,1)
    assert T*Matrix([0,1/w])==Matrix([-x,1])
    assert 0<R(1,9)<R(1,8)<R(1,7)<R(1,3)
check_boundary_character_equation()

# Surface characters §§168–181. The two speed exponents in Bochner,
# the three derivatives and the residual concentration.
def check_neumann_boundary_integral():
    from sympy import sqrt
    d=sqrt(21)-3
    lo=(5-sqrt(21))/2
    hi=(5+sqrt(21))/2
    assert 0<lo<1<4<hi
    assert simplify(6*(2-d)-d*d)==0 and simplify(d-2+2*lo)==0
    assert simplify((2*hi-2)**2-6*(2*hi))==0
    a,b,c,h,S,k,u,v,t=symbols("a b c h S k u v t")
    assert simplify((2-d)*a*a+d*S*h*a+R(3,2)*S*S*h*h-(d/sqrt(6)*a+sqrt(R(3,2))*S*h)**2)==0
    assert simplify(6*lo-15+3*sqrt(21))==0
    assert simplify(2-2*d+(2-2*k)-(4*lo-2*k))==0
    # C has components a,b,c,h. The trace in direction 2 is b+h.
    fx,fy=symbols("fx fy")
    dx_z1=S-fy*v-a*u-b*v
    dy_z2=S-fx*u-c*u-h*v
    result=dx_z1+dy_z2+((1-t)*fx+(a+c))*u+((1-t)*fy+(b+h))*v
    assert expand(result-2*S+t*(fx*u+fy*v))==0
check_neumann_boundary_integral()

# Surface characters §§182–193. The mixed cost of a ball and
# the order of vanishing compatible with a nonzero boundary flux.
def check_boundary_concentration_exponents():
    from sympy import sqrt, diff
    lo=(5-sqrt(21))/2
    Pstar=(13+sqrt(21))/8
    pa=4*sqrt(3)-3
    rhoa=1-1/pa
    dim=(7-sqrt(3))/8
    assert simplify(1+1/(4*lo)-Pstar)==0 and Pstar>2
    assert simplify(2-pa/(pa-1)-dim)==0
    assert simplify(1/rhoa-pa/(pa-1))==0
    assert R(1,2)<rhoa<1 and 3<pa<4
    t,e,z=symbols("t e z")
    w=t-R(1,2)
    L=R(1,4)+sqrt(R(1,12)+w*w/9)-w/6
    Q=2/(2-L)
    # Compare the squares at the right endpoint, with known positive signs.
    a=2*(1-rhoa)-R(1,4)+(rhoa-R(1,2))/6
    assert a>0 and simplify(a*a-R(1,12)-(rhoa-R(1,2))**2/9)==0
    assert simplify(L.subs(t,0)-R(2,3))==0
    assert simplify(diff(L,t).subs(t,0)+R(1,3))==0
    assert simplify(diff(2-Q*(1+t*e),t).subs(t,0)-R(3,8)+R(3,2)*e)==0
    assert expand(2-z+(2+e)*(-t*z)+2*t*z-(2-z-t*z*e))==0
    # The last local power in the iteration gives exponent eight.
    assert R(16,5)<(5+sqrt(21))/2 and R(5,2)*R(16,5)==8
check_boundary_concentration_exponents()

# Surface characters §§194–209. The two exponents used in the
# change of measure and the lower angle at the dimension threshold.
def check_sector_capacity_threshold():
    from sympy import sqrt
    p=R(5,3)
    t=R(21,10)
    assert 6*(1/p-1/t)<1 and p/(2-p)==5
    assert t/(t-1)==R(21,11)<2
    D=(7-sqrt(3))/8
    P=(13+sqrt(21))/8
    a=(1+sqrt(3))/(6+sqrt(21)+sqrt(3))
    assert simplify((1-D)/(P-D)-a)==0
    assert 0<a<R(2,9)
    assert simplify((1/a-P)/(1/a-1)-D)==0
    # The logarithmic mean on one interval has coefficient T/alpha.
    s,r=symbols("s r", positive=True)
    assert simplify((s*s/(s*r+1)/(s+4)-1/r)+(4*r*s+s+4)/(r*(s*r+1)*(s+4)))==0
check_sector_capacity_threshold()

# Surface characters §§210–227. The logarithmic mean, the radial
# differential inequality, and the product of the costs over the tree.
def check_sector_flux_growth():
    from sympy import sqrt, diff
    u,v,r,h,b,t,n,k,e,l=symbols("u v r h b t n k e l")
    assert simplify(diff((1+t*t)**R(-1,2)*t,t)-(1+t*t)**R(-3,2))==0
    assert expand(b-2*b*b-(R(1,8)-2*(b-R(1,4))**2))==0
    assert sqrt(R(1,8))<R(1,2)
    assert expand(h-b*h-(1-b)*h)==0
    # The mass quotient in the exterior gradient cancels at the outer cutoff.
    assert simplify(r*r*(u/v)*v/((l*r)**2*u)-1/l**2)==0
    s=(1-l)/2-l*e
    assert expand(-n-1+k+k*e+(n-k)/2-(-1-(n-k)/2+k*e))==0
    assert expand(-n-1+l*n+l*n*e+(n-l*n)/2-(-1-s*n))==0
check_sector_flux_growth()

# Surface characters §§228–239. Entropy slopes, relative mass
# and area, and the two endpoint powers of the flux field.
def check_heat_entropy_and_mass():
    from sympy import sqrt
    d,g=symbols("d g")
    k=symbols("k", positive=True)
    a=sqrt(1+1/(2*k))-1
    Q=k*g*g-g+d+d*d/2
    assert expand(Q-(g+d-1/k+k*(g-1/k)**2+d*d/2))==0
    assert simplify(Q-(k*(g-1/(2*k))**2+(1+a)*(d-a)+(d-a)**2/2))==0
    rho=symbols("rho",real=True)
    D=sqrt(5+(2*rho-1)**2)
    c=2/D
    x=(D-2*rho+1)/10
    G=(1-(rho-R(1,2))*c)/5
    A=c/4+G/2
    B=c/4-G/2
    assert simplify(2*(A+B)-c)==0
    assert simplify(4*G-2*B-1+c*rho)==0
    assert simplify(2*G**2+A*A+B*B-c*x)==0
    h,u,v,z=symbols("h u v z")
    # Turn the unit frame so that B0 is along the first axis.
    y=(A+B)*z-B
    r=2*(h-G)**2+(u-y)**2+2*v*v+(h-u+B)**2+A*A-y*y
    assert simplify(2*h*h+u*u+2*v*v+(h-u)**2-(h+c*(u*z-rho*h-x)+r))==0
    assert simplify(A*A-y*y-(A+B)*(1-z)*(A-B+(A+B)*z))==0
    assert simplify(1-x.subs(rho,1)-(11-sqrt(6))/10)==0
    P=1+(1-x.subs(rho,0))/(5-sqrt(21))
    assert P>(13+sqrt(21))/8 and simplify(P-1-(9-sqrt(6))/(10*(5-sqrt(21))))==0
check_heat_entropy_and_mass()

# Surface characters §§240–259. The two contractions of the
# ambient Hessian, the two divergences and the transverse equations.
def check_heat_equality_obstruction():
    from sympy import Matrix, diag, eye, zeros, trace
    u,v,z,r,s,t=symbols("u v z r s t")
    D=Matrix([[u,v],[v,z]])
    S=Matrix([[r,s],[s,t]])
    J=zeros(6)
    J[2:4,0:2]=eye(2)
    J[0:2,2:4]=-eye(2)
    J[5,4]=1
    J[4,5]=-1
    P=diag(D,S,trace(S),-trace(S))
    assert expand(trace(P*J.T*P*J)-2*trace(D*S)+2*trace(S)**2)==0
    a,b,p,q,A,B,D=symbols("a b p q A B D")
    G=a-b
    n=2+G
    k=2*G-2*G**2
    error=G-a*a-b*b-2*G**2
    assert expand(a*(1-2*G-a)-b*(1-2*G+b)-error)==0
    assert expand(k-((a+b)*(1+a)-b*n)-error)==0
    assert expand(a*n-k-(a+b)*(1-b)+error)==0
    assert expand((a+b)*(1-a+2*p*A)-b*n-k+error-2*(a+b)*(p*A-a))==0
    assert expand(p*(a-p*A)+q*q*D-p*(a-p*A-q*B)-q*(p*B+q*D))==0
    assert R(1,2)+R(2,5)==R(9,10)
check_heat_equality_obstruction()

# Surface characters §§260–277. Local interpolation, scale
# invariance, the covering exponent, and a change of centres.
def check_cover_of_boundary_zeros():
    from sympy import sqrt
    N=R(12,5)
    assert N*(R(1,2)-R(1,6))==R(4,5)<1
    assert R(1,6)+R(1,2)+R(1,3)==1
    assert N-2==R(2,5)<(11-sqrt(6))/10
    a=symbols("a",positive=True)
    assert simplify(2**(-a)*2**(-a-3)-2**(-2*a-3))==0
    assert simplify(2**a*2**(-a-2))==R(1,4)
    r,R0,M,A=symbols("r R0 M A",positive=True)
    # V in the dilated metric corresponds to R0 V in the original one.
    assert simplify((r/R0)**2*R0**4-r**2*R0**2)==0
    assert simplify((M/r**2)/(A/r**2)**2-r**2*M/A**2)==0
check_cover_of_boundary_zeros()

# Surface characters §§278–290. The relative costs of the balls
# and conversion of the two covering exponents into a diameter bound.
def check_the_diameter_deficit():
    from sympy import sqrt
    x0,x1,h=(sqrt(6)+1)/10,(sqrt(6)-1)/10,sqrt(R(3,2))
    d,L,t,b=symbols("d L t b")
    assert simplify(-d-h*d**2/2+h*(d+1/h)**2/2-1/sqrt(6))==0
    assert R(2,5)<1-x1-1/sqrt(6)<1-x1
    assert x0/(1-x0)<R(8,15)
    assert simplify(1-L+(L-1)/(2-L)*(2-L))==0
    assert expand((1+b)*(t-L)+1-t-(1-L+b*(t-L)))==0
    assert R(20,8)<3 and R(3,20)<R(1,4) and R(6,10)<1
check_the_diameter_deficit()

# Surface characters §§291–306. Average over a disk, cancellation
# of the two Christoffel terms, and the weighted index estimate.
def check_surface_index_form():
    from sympy import Matrix, eye, trace, integrate, log, factor
    r=symbols("r",positive=True)
    assert integrate(8*r*(-log(r)-R(1,2)+r*r/2),(r,0,1))==1
    assert integrate(2*r*r*r,(r,0,1))/2==R(1,4)
    a,b,c,d,x,y,u,v,l,L=symbols("a b c d x y u v l L")
    A=Matrix([[a,-b],[b,a]])
    Ap=Matrix([[c,-d],[d,c]])
    T=Matrix([x,y])
    g=Matrix([u,v])
    z=Matrix([c,d])*l+L*A*Matrix([x*u+y*v,y*u-x*v])
    assert expand(z.dot(z)-l*l*(c*c+d*d)
                  -2*l*L*T.dot(Ap*A.T*g)
                  -L*L*g.dot(g)*T.dot(T)*(a*a+b*b))==0
    p=Matrix([a,b])
    conn=-g*p.T-p*g.T+g.dot(p)*eye(2)
    assert expand(p.dot(T.dot(T)*g-2*T.dot(g)*T)-T.dot(conn*T))==0
    D=Matrix([[a,b],[b,-a]])
    assert D.T*D==trace(D.T*D)/2*eye(2)
    for eps in [-1,1]:
        q,H,z,dz,U,dU,t,dt=symbols("q H z dz U dU t dt")
        # U is <V,T>, and t is the scalar cutoff.
        dq=-eps*H*q/2
        deriv=2*t*dt*q*U+t*t*dq*U+t*t*q*dU
        assert expand(-4*t*t*q*dU+4*deriv-(8*t*dt-2*eps*t*t*H)*q*U)==0
    assert expand(a*a+2*b*b+R(5,2)*c*c-2*c*(a+b)
                  -(a-c)**2-2*(b-c/2)**2-c*c)==0
    assert R(1,5)==1-R(12,5)/3
    assert R(2,3)+R(1,4)<1
check_surface_index_form()

# Surface characters §§307–324. Joint costs, the two mean rows,
# the endpoint exponents and the radial term of the primitive.
def check_the_positive_chords():
    from sympy import Matrix,sqrt,diff
    f,h,r=symbols("f h r",positive=True)
    # h denotes H times the scalar test, f its derivative.
    assert expand(R(5,2)*(h-R(2,5)*f)**2-R(7,5)*f*f
                  -(R(5,2)*h*h-2*h*f-f*f))==0
    assert R(1,2)+1/(5-4*R(1,2)**2)==R(3,4)
    assert expand(R(3,4)*f*f-(f*f/2+h*f-h*h)-(f/2-h)**2)==0
    assert R(7,20)*(R(1,2)+R(2,5)*R(3,4))==R(7,25)
    for eps in [-1,1]:
        t=-eps*R(1,2)
        a=sqrt(R(7,20)*(R(1,2)+2*t*t/5))
        assert simplify(a-t/5-(sqrt(21)+eps)/10)==0
        assert 0<a-t/5<1
    a,b,c,d=symbols("a b c d")
    R0=Matrix([[0,-1],[1,0]])
    P=Matrix([[a,b],[c,d]])
    adj=Matrix([[d,-b],[-c,a]])
    assert R0*adj==P.T*R0
    x,y=Matrix([a,b]),Matrix([c,d])
    assert Matrix.hstack(x,R0*y).det()==x.dot(y)
    assert expand((x-y).dot(x-y)+2*x.dot(y)-x.dot(x)-y.dot(y))==0
    # Radial derivative in the limit cone, 0 <= a < 1.
    assert simplify(diff(r**(2-2*a)/(2*(1-a)**2),r)-r**(1-2*a)/(1-a))==0
check_the_positive_chords()

# Surface characters §§325–337. A certificate for one triangle of
# the time square. Compute all bounds with rational arithmetic.
def check_the_ordered_integrals():
    from math import factorial
    from sympy import Poly
    p,c,r,a,mu=R(11,10),R(1,8),R(3,4),R(2,5),R(1,7)
    s,v=symbols('s v')
    rem=R(5,3)*p*p-2*p-r*(r-1)+(2*r*a-R(10,3)*p*c)*s+(R(5,3)*c*c-a*a)*s*s
    assert rem.coeff(s,2)<0 and rem.subs(s,0)>0 and rem.subs(s,1)>0
    assert expand(s*s*(2*((p/s-c)**2-p/s**2)-(p/s-c)**2/3-(r/s-a)**2+r/s**2)-rem)==0
    def E(x):
        return sum(x**k/factorial(k) for k in range(4))
    def moment(f,u,alpha):
        return expand(sum(b/(j+alpha+1) for (j,),b in Poly(f,u).terms()))
    N=moment(E(-2*c*s),s,2*p)
    assert N==R(93365,361088)>R(129,500)
    P=moment(mu*E(s*(a*(1-v)+c*v)),v,r-p)
    Q=moment((p-c*s*v)*E(s*(a*(1-v)-c*v)),v,r+p-1)
    assert [P.coeff(s,i) for i in range(5)]==[
        R(20,91),R(5,78),R(4675,463008),R(43235,38628096),0]
    assert [Q.coeff(s,i) for i in range(5)]==[
        R(22,37),-R(73,8436),R(8005,1484736),R(65089,384051712),-R(46745,4857735168)]
    G2=moment(P**2,s,2-2*p)-2*moment(P*Q,s,1)+moment(Q**2,s,2*p)
    assert G2<R(304,10000)<R(1744,10000)**2
    assert 1/(3-2*p)<R(9,8)**2 and 1/(1+2*p)<R(9,16)**2
    tail=a**4/(24*(1-a))
    assert tail==R(2,1125)
    err=tail*(R(9,8)*mu/(1+r-p)+R(9,16)*p/(p+r))
    assert err<R(11,10000) and R(1755,10000)**2<R(31,1000)
    assert R(3,11)/mu*(R(5,6)*R(129,500)-R(121,18)*R(31,1000))>R(1,80)
    assert 4-R(1,3)==R(11,3) and 1-R(1,6)==R(5,6)
check_the_ordered_integrals()

# Surface characters §§338–353. Normalized Poisson data, inverse
# moments, and both orders of the pair of volume weights.
def check_local_inverse_powers():
    dim,p,q,r=R(12,5),R(11,4),R(15,8),R(88,45)
    assert dim*(1/q-R(1,8))==R(49,50)<1
    assert dim<p<3 and R(3,2)<q<r<2
    assert 1/p+R(1,8)+1/r==1
    assert p/3==R(11,12)<1 and 1/(3*p/4)>1/p
    assert R(4,11)+R(2,7)<R(2,3)
    a,t=symbols("a t")
    for eps in (-1,1):
        for sigma in (-1,1):
            for j in (0,1):
                lam=(-1)**j*eps*sigma
                assert expand(eps*sigma*(a-j*t)-lam*(a if not j else t-a))==0
                L,c=R(7,12),R(lam,12)
                m=2/(L-c)
                assert m in (3,4) and m>dim and 1+c*m/2==L*m/2
                assert 0<m*r/2<m
                assert m*r/2*L/2<1+m*r/2*c/2
check_local_inverse_powers()

# Disk tangents §§18–33. Two different frames on one geodesic.
def check_the_rotated_primitive():
    from sympy import Matrix
    a,b,c,d=symbols('a b c d')
    Q=Matrix([[0,-1],[1,0]])
    A=Matrix([[a,b],[c,d]])
    assert Q*A==Matrix([[d,-c],[-b,a]])*Q
    S=Matrix([[a,b],[b,c]])
    assert Q*S+S*Q==S.trace()*Q
    n=R(12,5)
    assert 1-2/n==R(1,6) and n/12==R(1,5)
    assert 1-2*n/5==R(1,25)
    for eps in [-1,1]:
        for j in [0,1]:
            sign=eps*(-1)**j
            qp,qm=R(24,7-sign),R(24,7+sign)
            x,y=n/qp,n/qm
            assert min(qp,qm)>R(5,2)
            assert y+n/12<=1 and 1-x>=R(1,5) and 1+y<=R(9,5)
            assert x in [R(3,5),R(4,5)] and y in [R(3,5),R(4,5)]
check_the_rotated_primitive()

# Disk tangents §§34–42. Lipschitz truncation, the choice of the
# negatively transported direction, and the two relative costs.
def check_the_local_flux():
    from sympy import sqrt
    s,t=R(14,5),R(8,5)
    assert R(4,15)+1/s<1/t and 1-1/s-1/t==R(1,56)
    assert s*(1-1/t)-1==R(1,20)
    h,p,w=symbols('h p w',positive=True)
    S,H=symbols('S H')
    b2=h*h/(p*p+h*h)
    for eps in [-1,1]:
        l=(1+eps)//2
        a=w**(-1-eps)
        N=[p,p*w**(-eps)]
        assert a*p**2==N[l]**2 and a*p*w==N[1]
        assert N[1-l]==w*N[l]
        assert simplify(-eps*(1-b2)*S+l*H-(S if not l else H-S)-eps*b2*S)==0
        rho=1-l
        c=2/sqrt(5+(2*rho-1)**2)
        x=(sqrt(5+(2*rho-1)**2)-2*rho+1)/10
        assert simplify(1/c-sqrt(R(3,2)))==0
        assert simplify(1-x-(11-2*l-sqrt(6))/10)==0
        assert 1-x>R(2,5)
check_the_local_flux()

# Disk tangents §§43–51. Trace shifts for one direction, spherical
# bounds for the two potentials, growth powers and arc orientation.
def check_the_boundary_primitive():
    from sympy import sqrt,Matrix
    P,N,tp,tn,tau,rho=symbols("P N tp tn tau rho",real=True)
    t,ell=(tp+tn)/2,(tn-tp)/2
    a=(P-N+ell)/2
    assert expand(-a+rho*(t-tau/3)-(-P/2+(2*rho+1)*(tp-tau/3)/4+N/2+(2*rho-1)*(tn-tau/3)/4))==0
    for T in (tp,tn):
        assert expand((tau-T)**2/2+T**2-tau**2-R(3,2)*(T-tau/3)**2+2*tau**2/3)==0
    x=R(5,7)
    assert (sqrt(3+(1+2*x)**2)+sqrt(3+(1-2*x)**2))/6-x/3<R(4,7)
    D=sqrt(rho**2+R(2,3))
    b,y=1/D,(D-rho)/2
    A,H=symbols("A H")
    assert simplify(H**2+3*A**2/2-H-b*(A-rho*H-y)-(H-(1-rho*b)/2)**2-3*(A-b/3)**2/2)==0
    assert R(3,5)>(sqrt(R(6,5))-1)*sqrt(R(3,2))
    assert (1+sqrt(6))/10<R(1,2) and 2/sqrt(6)<1
    assert R(1,2)<(3-sqrt(R(5,3)))/2<1
    Q=Matrix([[0,-1],[1,0]])
    v=Matrix([P,N])
    assert Matrix([A,H]).dot(v)==A*(Q*v)[1]-H*(Q*v)[0]
check_the_boundary_primitive()

# Disk tangents §§52–60. The two trace exponents, an orthogonal
# test for the contact measure, and the growth of the covering cost.
def check_the_restriction_to_record_values():
    from sympy import Matrix,sqrt
    n=R(12,5)
    assert 1-n/12==R(4,5) and n-R(4,5)==R(8,5)<2
    assert 2*R(1,12)+R(1,3)==R(1,2)
    x0,x1=(1+sqrt(6))/10,(sqrt(6)-1)/10
    assert n-(1-x1)<2 and 1-x1-1/sqrt(6)>R(2,5)
    assert sqrt(R(3,2))>1 and 1+x0<2
    a,b,c,w=symbols('a b c w')
    S=Matrix([a,b])
    Q=Matrix([[0,-1],[1,0]])
    assert w*S.dot(Q*S)==0
    assert expand((S+c*Q*S).dot(S)-S.dot(S))==0
check_the_restriction_to_record_values()

# Disk tangents §§61–69. Normalized area, the two densities,
# exponents and signs of the two flux formulas.
def check_planar_area_on_the_tangent():
    from sympy import sqrt,Matrix
    r,m,w,p,W0,n=symbols("r m w p W0 n",positive=True)
    for eps in (-1,1):
        l=(1+eps)//2
        omega,W=w**(-eps),W0**(-eps)
        N=[n,W*n]
        u=[p/n,omega*p/(W*n)]
        tau=r**2/m*N[1-l]/N[l]
        theta=w*r**2/m
        a=w**(-1-eps)
        assert simplify(u[1-l]-theta/tau*u[l])==0
        assert simplify(u[l]**2/tau-omega*p*p*m/(w*r**2*N[0]*N[1]))==0
        assert simplify(u[l]**2/tau-u[0]*u[1]/theta)==0
        assert simplify(a*m/(r*N[1])**2-1/(tau*W**(1+eps)*n*N[1])*a)==0
        assert simplify(N[0]*N[1]/W0-N[l]**2)==0
    assert R(5,14)+R(4,15)+R(1,12)<1 and R(5,7)+R(4,15)<1
    assert 2-sqrt(6)/5>1
    a,b,c,d=symbols('a b c d')
    x,y=Matrix([a,b]),Matrix([c,d])
    Q=Matrix([[0,-1],[1,0]])
    assert (Q*x).dot(y)==Matrix.hstack(x,y).det()
check_planar_area_on_the_tangent()

# Disk tangents §§70–76. Moving frame and divergence identities,
# the two truncation weights, absorption, and the adjoint coefficients.
def check_the_planar_second_order_inequality():
    from sympy import Matrix,diag,diff,exp
    a,b,c,d,x,y,e,f=symbols("a b c d x y e f")
    A,B,D=Matrix([a,b]),Matrix([b,c]),Matrix([c,d])
    S,Q=diag(1,-1),Matrix([[0,-1],[1,0]])
    alpha,eta=Matrix([x,y]),Matrix([e,f])
    H=A+D
    L=A-D-2*alpha
    J=Q*(2*B-eta)
    assert (J-L+S*H-2*alpha+Q*eta).applyfunc(expand)==Matrix([0,0])
    def wedge(u,v):
        return Matrix.hstack(u,v).det()
    assert expand(wedge(A-D,2*B-eta)+(L+2*alpha).dot(J))==0
    for sign in [-1,1]:
        R0=sign*Q
        C0=Matrix([[a,b],[b,c]])
        assert R0*C0+C0*R0==C0.trace()*R0
    s,t,T,P,N,Z=symbols("s t T P N Z",real=True)
    low=exp(t*s)-t*exp(s+(t-1)*T)
    assert simplify(low-diff(low,s)-(1-t)*exp(t*s))==0
    assert simplify(low.subs(s,T)-(1-t)*exp(t*T))==0
    assert expand(P**2-P*(P+2*Z)/3-P**2/2+2*Z**2/3-(P-2*Z)**2/6)==0
    assert expand(P**2/4+4*Z**2-2*P*Z-(P/2-2*Z)**2)==0
    p,q=symbols('p q',positive=True)
    assert simplify(p**2/(p*q)**2-1/q**2)==0
    assert simplify(q**2/(p*q)**2-1/p**2)==0
check_the_planar_second_order_inequality()

# Disk tangents §§77–88. Moser iteration, annular decay,
# the trace exponent and transformations of the density equation.
def check_the_planar_density_equations():
    from sympy import exp,diff
    s,k=symbols("s k",positive=True)
    assert simplify(1-(2*k+R(1,8))/(2*k+1)-7/(16*k+8))==0
    assert 3*R(1,12)+R(1,2)<1 and R(7,12)+R(1,3)<1
    sigma=symbols("sigma",positive=True)
    assert simplify(1-(2-2*sigma)/(2-sigma)-sigma/(2-sigma))==0
    p,q,x=symbols("p q x",positive=True)
    a,b,c,d,h,z=symbols("a b c d h z",real=True)
    rho=q/p
    assert simplify((p*q)**-1*rho*q**-2-1/(p*q)**2)==0
    assert simplify(q**4/(p*q)/rho-q**2)==0
    assert simplify(exp(-h)*diff(exp(3*h),h)-R(3,2)*diff(exp(2*h),h))==0
    assert simplify(exp(h)*diff(exp(3*h),h)-R(3,4)*diff(exp(4*h),h))==0
    assert expand((a+c)*x+(b+d)*z+2*(x*x+z*z)-3*(x*x+z*z)).subs({a:x-c,b:z-d}).expand()==0
    assert R(2,3)+R(4,15)<1 and R(2,5)+2==R(12,5)
check_the_planar_density_equations()

# Disk tangents §§89–97. The two energy densities and the
# exponents for Bochner and for the coverings by small balls.
def check_small_powers_at_the_boundary():
    from sympy import diff
    p,q,x,h,theta=symbols("p q x h theta",positive=True)
    E,G=p**-2,q**-2
    assert simplify(E*p**2-1)==0 and simplify(E*q**2-E/G)==0
    d=2-2*theta
    H=(x**2+h**2)**(-d/2)
    t=x**2/(x**2+h**2)
    assert simplify(x*diff(H,x)+d*H*t)==0
    assert expand(2-d*t-2*theta-d*(1-t))==0
    assert simplify(diff((x**2+h**2)**(theta/2),x)**2-H*theta**2*t)==0
    n=R(12,5)
    a,b,g=symbols("a b g",positive=True)
    alpha=R(2,5)+a+b
    beta=R(2,5)+a
    k=(2+beta-n)/2
    assert expand(k-a/2)==0 and expand(alpha+2-n-a-b)==0
    assert expand(alpha-beta-b)==0 and expand(n*(k*g/(2*n))/g-k/2)==0
check_small_powers_at_the_boundary()

# Disk tangents §§98–106. The frozen fundamental solution,
# the dual norms, and the two volume forms in the local limit.
def check_the_frozen_logarithmic_kernel():
    from sympy import log,sqrt,diff,pi,Matrix,diag
    c,u,v,ell,r,t,g,Rx,Rz,Gz,tau=symbols("c u v ell r t g Rx Rz Gz tau",positive=True)
    kernel=log(ell/sqrt(u*u+v*v/c))/(2*pi*sqrt(c))
    assert simplify(diff(kernel,u,2)+c*diff(kernel,v,2))==0
    assert simplify(-2*pi*r*sqrt(c)*diff(log(ell/r)/(2*pi*sqrt(c)),r)-1)==0
    metric=diag(c*g,g)
    assert metric.inv()==diag(1/(c*g),1/g)
    assert simplify(metric.det()-c*g*g)==0
    J=diag(t/sqrt(Rx),t)
    assert (J.T*diag(Rx,g/g)*J-t*t*diag(1,1))==Matrix.zeros(2)
    assert simplify(J.det()*sqrt(Rz)*Gz/(t*t*g)-sqrt(Rz/Rx)*Gz/g)==0
    assert simplify(J.det()*tau*Rz*Gz/(t*t*g)-tau*Rz*Gz/(sqrt(Rx)*g))==0
check_the_frozen_logarithmic_kernel()

# Disk tangents §§107–116. The coefficients in the frame,
# weighted trace, differentiated kernel and convolution exponent.
def check_the_matrix_of_the_dual_hessian():
    from sympy import Matrix,log,diff,sqrt,pi
    p,q,u,v,c,l=symbols("p q u v c l",positive=True)
    a,b,f,d,r,A,x,y=symbols("a b f d r A x y")
    C1=Matrix([[a,b],[b,f]])
    C2=Matrix([[b,f],[f,d]])
    D=Matrix([x/p,y/q])
    C=x/p*C1+y/q*C2
    B=C[0,1]
    rot=Matrix([[0,1],[-1,0]])
    der=B*rot*D+Matrix([D[0]*C[0,0],-D[1]*C[1,1]])
    L=(der-C*D).applyfunc(expand)
    assert L[0]==0
    assert simplify(p*q*L[1]+2*x*x*q/p*b+4*x*y*f+2*y*y*p/q*d)==0
    E,G=1/p**2,1/q**2
    Ev,Gu,Gv=2*E*b/q,-2*G*f/p,-2*G*d/q
    assert simplify(L[1]*q-(-x*x*Ev+2*x*y*Gu+y*y*Gv)/G)==0
    assert simplify(r/G*(-(r*G+A*Gv)+A*Gv)+r*r)==0
    kernel=log(l/sqrt(u*u+v*v/c))/(2*pi*sqrt(c))
    assert simplify(diff(kernel,v)+v/(2*pi*sqrt(c)*(c*u*u+v*v)))==0
    n=symbols("n",integer=True,positive=True)
    assert simplify(1+n*((n-1)/n-1))==0
check_the_matrix_of_the_dual_hessian()


def check_interval_cylinder():
    """Local projection, area exponent and the rank-four phase tests."""
    from sympy import Matrix, eye, zeros, Rational, symbols, simplify
    r, u, s, t, v, V, m = symbols('r u s t v V m', positive=True)
    xi2 = V / r**4
    assert simplify((r**-6 * V * r * r) / xi2) == 1
    assert simplify((m * V / r**3) / (V * xi2)**Rational(1, 2) - m/r) == 0
    assert simplify(xi2.subs(V, r*u*s*t*v) / r - (u/r)*(s/r)*(t/r)*(v/r)) == 0
    assert 2 * (1 + Rational(1, 256)) - 2 == Rational(1, 128)
    J, K = zeros(4), zeros(4)
    for form, a, b, sign in [(J, 0, 2, 1), (J, 1, 3, -1),
                             (K, 0, 3, 1), (K, 1, 2, 1)]:
        form[a, b], form[b, a] = sign, -sign
    x, y = symbols('x y', real=True)
    A = x*J + y*K
    assert simplify(A.T*A - (x*x + y*y)*eye(4)) == zeros(4)
    assert simplify(A.det() - (x*x + y*y)**2) == 0
    w = Matrix(symbols('w0:4', real=True))
    contraction = w.T*A.T*A*w
    assert simplify(contraction[0] - (x*x+y*y)*w.dot(w)) == 0
    # For a unit axial vector the discarded component has squared norm
    # at most x^2+y^2 out of the squared norm 2(x^2+y^2).
    assert simplify(sum(A[a,b]**2 for a,b in combinations(range(4), 2))
                    - 2*(x*x + y*y)) == 0


check_interval_cylinder()


def check_transverse_circle():
    """Restrictions of the three self-dual forms and a character calculation."""
    from sympy import Matrix, eye, zeros, symbols, expand
    a, b, c, d = symbols('a b c d', real=True)
    forms = [zeros(4) for _ in range(3)]
    for B, i, j, sign in [(0, 0, 1, 1), (0, 2, 3, 1), (1, 0, 2, 1),
                          (1, 1, 3, -1), (2, 0, 3, 1), (2, 1, 2, 1)]:
        forms[B][i, j], forms[B][j, i] = sign, -sign
    v = Matrix([a,b,c,d])
    F = Matrix.hstack(v, *(A*v for A in forms))
    assert (F.T*F - v.dot(v)*eye(4)).applyfunc(expand) == zeros(4)
    q = Matrix(symbols('q0:4', real=True))
    # Projection of a fixed vector against the three symplectic planes.
    B = sum(((v.T*A*q)[0]*A for A in forms), zeros(4))
    assert (B*v - (q.dot(v)*v-v.dot(v)*q)).applyfunc(expand) == zeros(4, 1)
    assert (B*q - (q.dot(q)*v-q.dot(v)*q)).applyfunc(expand) == zeros(4, 1)
    # A primitive integral direction in a two-dimensional torus.
    for i,j in product(range(-4,5), repeat=2):
        if gcd(i,j) != 1:
            continue
        n = (-j,i)
        for s,t in product(range(-3,4), repeat=2):
            if s*j != t*i:
                assert s*n[0]+t*n[1] != 0


check_transverse_circle()


def check_three_plane_test():
    """Three signed duals on a 3-plane and the exponent of the heat estimate."""
    from sympy import Matrix, symbols, expand
    A = Matrix(4,3, symbols('p:12'))
    area_vectors = []
    for a,b in ((1,2), (2,0), (0,1)):
        def minor(h,k):
            return A[h,a]*A[k,b]-A[h,b]*A[k,a]
        area_vectors.append([minor(0,1)+minor(2,3),
                             minor(0,2)-minor(1,3),
                             minor(0,3)+minor(1,2)])
    D = Matrix(area_vectors)
    gram = A.T*A
    # For orthonormal columns the signed Hodge duals form a positive frame.
    assert (D*D.T-gram.adjugate()).applyfunc(expand) == Matrix.zeros(3)
    assert expand(D.det() - gram.det()) == 0
    # Dominant midpoint errors z and z^(-4N)*sqrt(E) with z=E^beta.
    N = 6
    beta = F(1,8*N+2)
    assert beta == F(1,50) == F(1,2)-4*N*beta
    # A sweep at radius r differentiates two spatial coordinates.
    assert 3-2 == 1
    assert 2*N * F(1,F(1,2)**2) == 48


check_three_plane_test()

def check_cylinder_rotation():
    """Section 29, and exponents in Sections 33 and 34 of Interval cylinders."""
    from sympy import Matrix, eye, symbols, expand
    a,d,f,s,t = symbols('a d f s t')
    def generator(x,y,z):
        return Matrix([[0,-x,-y,-z],[x,0,z,-y],
                       [y,-z,0,x],[z,y,-x,0]])
    I = Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
    J = Matrix([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]])
    A = generator(a,d,f)
    for k in (I, J, I*J):
        assert A*k == k*A
        assert (A*k).trace() == 0
    w,z,B,C = eye(4).columnspace()
    S = [generator(a,0,0),generator(0,d,f),generator(0,f,-d)]
    vertical = Matrix.hstack(-t*w,B,C)
    horizontal = Matrix.hstack(s*w,z)
    for j in (0,1):
        H = Matrix.vstack(*[-horizontal[:,j].T*m*vertical for m in S])
        assert H == H.T
        if j == 0:
            assert expand(t**2*(H*H).trace() - 2*s**2*t**2*(d**2+f**2)) == 0
    brackets = Matrix.hstack(*(S[0]*vertical[:,i]-S[i]*vertical[:,0]
                               for i in (1,2)))
    assert S[1]*C == S[2]*B
    assert brackets[:2,:] == Matrix.zeros(2)
    assert expand(brackets[2:,:].det()-a**2+t**2*(d**2+f**2)) == 0
    rot = -s*horizontal.T*S[0]*horizontal
    assert (rot.T*rot).trace() == 2*s**4*a**2
    assert 5*(F(1,2)-F(3,5)/6) == 2
    # (rho^alpha)'' / (alpha rho^alpha) = h' + alpha*h^2.
    assert 3*F(1,3) == 1


check_cylinder_rotation()

def check_angular_projection_on_a_strip():
    """Sections 36, 40 and 43, with a nonzero axial correction allowed."""
    from sympy import Matrix, symbols, eye, expand, factor
    x,y,p,q,d0,d1,d2,j,h1,h2 = symbols("x y p q d0 d1 d2 j h1 h2")
    # A trace-free symmetric Hessian applied to a unit vector.
    H = Matrix([[x,y],[y,-x]])
    assert H**2 == (x*x+y*y)*eye(2)
    assert 2*(H.T*H).trace() == 4*(H[:,0].dot(H[:,0]))
    # Basis e, Je, a, Ja, Ka, JKa. The real contraction is J-free on L.
    J = Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
    K = Matrix([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]])
    L = J*K
    I = p*J+q*L
    R = -K*I
    assert R*I+I*R == Matrix.zeros(4)
    assert (R.T*R).applyfunc(expand) == (p*p+q*q)*eye(4)
    a = eye(4)[:,0]
    b = I*a
    # Work modulo p^2+q^2=1, leaving the angle unfixed.
    l = h1*R*a-h2*K*a
    assert a.dot(l) == b.dot(l) == 0
    axial = -j*(L*a).dot(b)
    slope = -d1*(K*b).dot(l)+d2*(K*a).dot(l)+d0*axial
    target = (R*(d1*a+d2*b)).dot(l)-q*d0*j
    assert factor(slope-target) == d2*h2*(p**2+q**2-1)
    Ha,Hb = Matrix([[x,-y],[-y,-x]]), Matrix([[y,x],[x,-y]])
    assert Ha[:,0] == Hb[:,1]
    assert (Ha.T*Ha).trace() == 2*(x*x+y*y)


check_angular_projection_on_a_strip()

def check_strip_normalizations():
    """The energy loss, projection and intersection coefficients in Sections 47-54."""
    from sympy import symbols, simplify
    r,s,t,v,B,D,h,A,w,L,mu = symbols('r s t v B D h A w L mu',positive=True)
    a,b,c = s/r,t/r,v/r
    q,rho,zeta = a/B,b*B/a,c*B/a
    assert simplify((r**2*s*t*v)/r**3 - (s**3/r)*rho*zeta/B**2) == 0
    assert simplify(r*a**2/(q*r)**2 - B**2/r) == 0
    V = 1/(6*D**6)
    Vp = V*mu/r**6
    Q = w/L
    area = Q*Vp/(a*q**2)
    assert simplify(b*q**3*area*B*L/(rho*Vp)-w*q) == 0
    assert simplify(a*q**3*area/Vp-Q*q) == 0
    delta = a/(Vp*r**2*D**2*h)
    assert simplify(delta*area*(q*r)**2*D**2*h-Q) == 0
    assert simplify((a**(-3))*(a/b)**4-a/b**4) == 0
    assert simplify(V/(r**2*t**2) - V/(r**4*b**2)) == 0


check_strip_normalizations()

def check_tilted_fiber_correction():
    """Sections 56-64. The horizontal component and the two normalizations."""
    from sympy import Matrix, eye, symbols, factor, simplify
    # Rational parametrization of p^2 + q^2 = 1. The direction e is separate.
    t, a, b = symbols("t a b", real=True)
    p, q = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    J = Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
    K = Matrix([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]])
    I = p*J + q*J*K
    u = eye(4)[:,0]
    v = -K*I*u
    E, W = Matrix.hstack(u,I*u), Matrix.hstack(v,I*v)
    assert (E.T*W).applyfunc(simplify) == Matrix.zeros(2)
    assert factor((J*v).dot(I*v)-p) == 0
    lam = W * Matrix([a,b])
    w = -I*lam/p
    B = J*w-lam
    assert (W.T*B).applyfunc(simplify) == Matrix.zeros(2,1)
    assert factor(B.dot(B)-(1/p**2-1)*(a*a+b*b)) == 0
    C = Matrix([-a*(J*x).dot(I*v)+b*(J*x).dot(v) for x in (u,I*u)])
    assert (C+p*E.T*B).applyfunc(simplify) == Matrix.zeros(2,1)
    f,A,Q,x,y = symbols("f A Q x y", positive=True)
    assert simplify(p*f/(p*A)-f/A) == 0
    assert simplify(p*(A/(x*y))/(p*A)*x-1/y) == 0
    assert simplify(p*A*Q/A-p*Q) == 0


check_tilted_fiber_correction()

def check_cylinder_lattice_periods():
    """Sections 67, 72, 75 and 76. Algebra and the local orders, not analytic extension."""
    from sympy import Matrix, symbols, eye, simplify, expand, Rational, pi
    x,y,p,q = symbols('x y p q',real=True)
    v = Matrix([x,y])
    J = Matrix([[0,-1],[1,0]])
    A = Matrix([[p,q],[q,-p]])
    B = Matrix([[q,-p],[-p,-q]])
    assert B == -J*A
    T = Matrix.hstack(-A*v,-B*v)
    N = (x**2+y**2)*eye(2)-2*v*v.T
    assert T*J == -J*T
    assert (N*T*J-J*N*T).applyfunc(expand) == Matrix.zeros(2)
    assert simplify((T.T*T).trace()-2*(x*x+y*y)*(p*p+q*q)) == 0
    a,b,t = symbols('a b t')
    h = t**-2+a*t**2/20+b*t**4/28
    res = expand(h.diff(t)**2 - 4*h**3+a*h+b)
    assert all(res.coeff(t,n)==0 for n in range(-6,1))
    assert 60*pi**4/45 == 4*pi**4/3
    assert 140*2*pi**6/945 == 8*pi**6/27
    D = expand((4*pi**4*(1+240*t)/3)**3-27*(8*pi**6*(1-504*t)/27)**2)
    assert D.coeff(t,0)==0 and D.coeff(t,1)==1728*(4*pi**4/3)**3
    assert {min(3*i,2*j) for i in range(5) for j in range(7)
            if 0<min(3*i,2*j)<12} == {2,3,4,6,8,9,10}
    assert {3*i for i in range(5) for j in range(7)
            if 3*i==2*j and 3*i<12} == {0,6}
    # log Q gains 2 log |h'| and log |discriminant| gains 12 log |h'|.
    assert 2-12*Rational(1,6) == 0
    assert (2*pi/6)/4 == pi/12
    assert (pi/12)*24 == 2*pi


check_cylinder_lattice_periods()

def check_cylinder_weighted_grid():
    """Sections 80-96. Linear algebra, rescaling and the finite graph identity."""
    from sympy import Matrix, eye, diag, symbols, simplify, zeros
    X,Y,g,h = symbols("X Y g h")
    T = Matrix([[g,h],[h,-g]])
    C = diag(0, X*T+Y*Matrix([[h,-g],[-g,-h]]))
    J = zeros(3).row_join(-eye(3)).col_join(eye(3).row_join(zeros(3)))
    S = diag(-C,C)
    assert (C.T*C).trace().expand() == (2*(X**2+Y**2)*(g**2+h**2)).expand()
    assert S*J == -J*S and J*S == (J*S).T
    a, b, r, w, L, V = symbols("a b r w L V",positive=True)
    tau = b/a
    assert simplify(V/(a*b**2)*a/b**4 - V/b**6) == 0
    assert simplify(w/L*L/tau*b**4/a - w*b**3) == 0
    E = (b*r)**2*a/(b**4*tau)*b**3/a
    assert simplify(E-r*r*a) == 0
    assert simplify(E/(a*tau**2)-(r/tau)**2) == 0
    assert simplify(b/tau-a) == 0
    # A loop and a branch. Columns are the oriented edges, the last is a loop.
    D = Matrix([[-1,0,1,0,0],[1,-1,0,-1,0],[0,1,-1,0,0],[0,0,0,1,0]])
    k = Matrix(symbols("k0:4"))
    k = k.col_join(Matrix([-sum(k)]))
    incoming = Matrix([k[2],k[0],k[1],k[3]+k[4]])
    correction = Matrix([incoming[0],-incoming[2],0,-incoming[3],0])
    assert (D*correction+incoming).applyfunc(simplify) == zeros(4,1)


check_cylinder_weighted_grid()

def check_period_grid_and_primitive_degree():
    """Sections 98-114. Discrete estimates, orientation and degree scales."""
    from sympy import Matrix, eye, symbols, simplify, factor
    for n,m in [(1,3),(2,3),(3,4)]:
        # Binary test functions, time has free ends and the columns are periodic.
        for z in range(1<<(n*m)):
            def value(i,j):
                return (z >> (m*i+(j%m))) & 1 if 0<=i<n else 0
            tv_t = sum(abs(value(i,j)-value(i-1,j)) for i in range(n+1) for j in range(m))
            tv_s = sum(abs(value(i,j)-value(i,j-1)) for i in range(n) for j in range(m))
            assert z.bit_count() <= n*tv_t
            cut = min(sum(value(i,j)+value(i,j-1) for i in range(n)) for j in range(m))
            assert m*cut <= 2*z.bit_count()
            assert z.bit_count() <= tv_t*(tv_s+cut)
    t = symbols('t',real=True)
    p,q = (1-t*t)/(1+t*t),2*t/(1+t*t)
    J = Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
    K = Matrix([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]])
    I = p*J+q*J*K
    R = -K*I
    assert (J-p*I+q*R).applyfunc(factor)==Matrix.zeros(4)
    ex = eye(4)[:,0]
    for D in [ex,I*ex]:
        for Z in [ex,I*ex]:
            lam = R*Z
            assert factor((J*D).dot(I*lam)-q*D.dot(I*Z))==0
            # In the ordered basis U,n0,B,IB the coefficient of the four-form
            # wedged with kappa is kappa(D,I*lam) for a unit angular covector.
            E = Matrix.hstack(ex,I*ex,R*ex,I*R*ex)
            assert factor(E.det()-1)==0
    r,s,t,v,d = symbols("r s t v d",positive=True)
    V = r*r*s*t*v
    A,B = r*s/t,d*r*v*v/(s*t)
    assert simplify((t*v)**3*d/V-B*(t/r)**3)==0
    assert simplify((r*v)**3*d/V-B)==0
    assert simplify(A*B-d*r*r*(v/t)**2)==0
    a,b = s/r,t/r
    assert simplify(a*b*(a/b)*b**(-4)*(b**4/a)-a)==0
    assert simplify(a*b*b**(-4)*(b**4/a)-b)==0


check_period_grid_and_primitive_degree()

def check_period_pairing_and_mass_coordinate():
    """Sections 115-133. Determinant pairing, rescalings and trace constants."""
    from math import lcm
    from sympy import Matrix, symbols, simplify, factor
    a,b,c,e = symbols('a b c e',real=True)
    A,B = Matrix([[a,-b],[c,-e]]), Matrix([[b,a],[e,c]])
    def form_pair(U,V):
        return U[1,:].col_join(V[0,:]).det()-U[0,:].col_join(V[1,:]).det()
    assert form_pair(A,A)==form_pair(B,B)==2*(a*e-b*c)
    assert form_pair(A,B)==0
    e0 = lcm(*range(1,25))
    for n in range(1,25):
        for sign in (1,-1):
            M = sign*Matrix([[1,0],[n,1]])
            C = M-Matrix.eye(2)
            if sign==1:
                assert e0 % n == 0
            else:
                assert C.det()==4 and all(z.is_integer for z in e0*C.inv())
    r,s,t,v,d,D,rho,L,w,mu = symbols('r s t v d D rho L w mu',positive=True)
    V = 1/(6*D**6)
    area = rho*r/(w*mu)
    reciprocal_covol = (w/L)*V*mu/(r**3*s*t**2)
    assert simplify(2*r**2*t**2*D**4*area*reciprocal_covol-rho/(3*L*D**2*s))==0
    assert simplify(d**2*r**2*s*t*v/s**3-(d*r*v**2/(s*t))**2*(t/v)**3)==0
    h,l,g = symbols('h l g',real=True)
    total = h**2+l**2+(g**2+(h-l-g)**2)/2
    plus = 3*(l-h)**2/4
    minus = (h+l)**2/2+(2*g+l-h)**2/4
    assert factor(total-plus-minus)==0
    assert factor(total.subs(l,h)-2*h**2-g**2)==0
    # Sum of the two derivative measures and their limit at l=h.
    q,dq,dh,dl = symbols('q dq dh dl')
    Pa = (dq*(l-h)+q*(dl-dh))/2
    Ma = -(dq*(l+h)+q*(dl+dh))/2
    assert simplify(Pa+Ma+dq*h+q*dh)==0
    assert simplify((Pa+Ma).subs(dq,-q*h)-q*(h**2-dh))==0
    assert Pa.subs({l:h,dl:dh})==0


check_period_pairing_and_mass_coordinate()

def check_axis_wedge_and_integer_slope():
    """Sections 134-143. Orientation, Hessian trace, slope and primitive norms."""
    from sympy import Matrix, symbols, I, eye, simplify, expand
    x = eye(6)
    def theta(a,b,c):
        M = Matrix.hstack(a,b,c)
        return I*(M[:3,:]+I*M[3:,:]).det()
    def function_on_triple(A,j,k,l):
        args = [x[:,j],x[:,k],x[:,l]]
        ans = 0
        for m in range(3):
            aa = args[:]
            aa[m] = A*args[m]
            ans += theta(*aa)
        return expand(ans).as_real_imag()[1]
    # Anti-commuting symmetric Hessian in the U,JU frame.
    sym = symbols('h:12', real=True)
    def symmetric_part(h):
        u,v,w,a,b,c = h
        return Matrix([[u,v,w],[v,a,b],[w,b,c]])
    P,Q = symmetric_part(sym[:6]),symmetric_part(sym[6:])
    B = P.row_join(Q).col_join(Q.row_join(-P))
    def coeff(A,d,k):
        first = [j for j in range(3) if j!=d]+[k+3]
        rest = [j for j in range(6) if j not in first]
        return (-1)**(d+1)*x[:,first+rest].det()*function_on_triple(A,*rest)
    axis = Matrix.diag(-1,0,0,1,0,0)
    for d in range(3):
        for k in (1,2):
            assert coeff(axis,d,k) == -int(d==k)
    assert simplify(-sum(coeff(B,d,d) for d in (1,2))-B[3,3]+B[0,0])==0
    r,s,t,V,rho,L,w,mu,A,beta,c = symbols('r s t V rho L w mu A beta c', positive=True)
    area = rho*r/(w*mu)
    covol = L*r**3*s*t**2/(w*V*mu)
    C0 = r**2*s*t**2/V
    assert simplify(2*(A*beta/2)**2*covol*area-C0/2*A**2*beta**2*area**2*L/rho)==0
    assert simplify(-(6*c**2-2*c*6*c)-6*c**2)==0


check_axis_wedge_and_integer_slope()

def check_weak_traces_and_integer_slope():
    """Sections 144-160. Trace of the alternating contraction and monotonicity."""
    from sympy import Matrix, symbols, simplify, factor, diff, Function
    a,b,c,d,p,q,r,s = symbols("a b c d p q r s")
    # Columns describe Z1,Z2 in the oriented orthonormal frame.
    E = Matrix([[a,b],[c,d]])
    R = Matrix([[p,q],[r,s]])
    def wedge(v,w):
        return Matrix.hstack(v,w).det()
    paired = wedge(R*E[:,1],E[:,0])-wedge(R*E[:,0],E[:,1])
    assert factor(paired+E.det()*R.trace())==0
    # The density derivative is -2 lambda^-.
    Bee,Bnn = symbols("Bee Bnn")
    assert simplify(-2*Bee+(Bee+Bnn)-(Bnn-Bee))==0
    # Normalization on the circle in the coefficients of the two functionals.
    L,w,alpha,q0,H,period = symbols("L w alpha q0 H period", positive=True)
    shift = -alpha*w*period/(w/L)
    assert simplify(shift.subs(alpha,H/2)+L*H*period/2)==0
    x = symbols('x',real=True)
    T,S = Function('T')(x),Function('S')(x)
    Tp,Sp = diff(T,x),diff(S,x)
    Tpp = diff(Tp,x)
    assert factor(diff(S*Tp**2,x)-S*Tp*(2*Tpp+Tp*Sp/S))==0
    defect = -2*Tpp/T-(Sp/S)**2
    assert simplify(defect.subs(Tpp,-Tp*Sp/(2*S))-(Sp/S)*(Tp/T-Sp/S))==0


check_weak_traces_and_integer_slope()

def check_long_circle_normalization():
    """Sections 161-174. Two units, the closed combination and its derivative."""
    from sympy import symbols, Matrix, simplify, factor, Function, diff, sqrt
    r,s,t,V,mu,w,rho,L,A,P,k = symbols('r s t V mu w rho L A P k',positive=True)
    a0,ap,bp = mu/r,s/r,t/r
    Vp = V*mu/r**6
    assert simplify(r**2*s*r**(-3)*mu-a0*s)==0
    assert simplify(r**2*s*r**2/V-a0*ap/Vp)==0
    assert simplify(s/bp-r*s/t)==0
    # The endpoint has four differentials, the sweep has three.
    assert simplify(r**2*s/s**4*w*s**3/r**2-w)==0
    assert simplify(r**2*s/s**3*w*s**3/r**2-s*w)==0
    F1,F2 = symbols("F1 F2")
    e1,e2 = Matrix([1,0]),Matrix([0,1])
    assert F1*(F2*e2)-F2*(F1*e1)-F1*F2*(e2-e1)==Matrix.zeros(2,1)
    u = symbols('u',real=True)
    T,S,F = [Function(v,positive=True)(u) for v in ('T','S','F')]
    Tp = diff(T,u)
    ans = diff(sqrt(T)*F,u).subs({Tp:2*sqrt(T/S)*F,diff(F,u):-F**2/sqrt(S*T)})
    assert simplify(ans)==0
    second = diff(T*sqrt(T),u,2).subs(diff(T,u,2),-Tp*diff(S,u)/(2*S))
    assert simplify(second-3*sqrt(T)*Tp*(Tp/T-diff(S,u)/S)/4)==0
    assert simplify(sqrt((A**2*L/rho)*(rho*L))-A*L)==0


check_long_circle_normalization()

def check_one_circle_and_two_defects():
    """Sections 175-190. Projection, determinant and both square completions."""
    from sympy import symbols, Rational as R, factor, Matrix
    p,q,P,Q = symbols('p q P Q')
    x,y = Matrix([1-P*p,p]),Matrix([1-Q*q,q])
    assert factor(x.row_join(y).det()-(q-p+p*q*(Q-P)))==0
    u,v,w,z,l = symbols("u v w z l")
    def difference(a,b):
        return (a*(v**2+(w*w+(2*z-v)**2)/2)
                -b*(z**2+(w+v)*z/2)-(a*v-b*z)**2)
    assert factor(difference(R(3,2),R(6,5))-R(3,4)*(w-2*z/5)**2-6*z*z/25)==0
    assert factor(difference(1,R(8,9))-(v-2*z/3)**2/2-(w-4*z/9)**2/2)==0
    h,j,g = (u+v)/2,(v-u)/2,(u+w)/2
    logN = 2*h-g-j-2*l-z
    assert factor(2*l-h+j+g+z-v/2-u/2+logN)==0
    r,s,t,e,V,d,mu,L,H,area,A,F,L2 = symbols("r s t e V d mu L H area A F L2")
    C = r**2*s*t*e/V
    B = d*r*e**2/(s*t)
    a,W = mu/r,symbols('w0')
    assert factor(r**3*e**3*d/(6*V)-B*C/6)==0
    assert factor(V*mu/r**6/(s/r*t/r*e/r)-a/C)==0
    rho = W*a*area
    assert factor((A*W*a*F/L2)*(H*W*a/(C*L*L2))*area-
                  A*H*rho**2*F/(C*area*L*L2**2))==0


check_one_circle_and_two_defects()

def check_coclosed_primitive_space():
    """Interval cylinders, Sections 191-202. Fiber signs and normalized Kähler relations."""
    from sympy import I, im, re, expand, simplify, symbols
    w,add,inner = exterior_product,exterior_sum,contraction
    def scale(c,a):
        return {k:expand(c*v) for k,v in a.items() if expand(c*v)!=0}
    def ip(a,b):
        return expand(sum(t*b.get(k,0) for k,t in a.items()))
    x = [{(j,):1} for j in range(6)]
    kappa = add(*(w(x[j],x[j+3]) for j in range(3)))
    vol = scale(R(1,6),w(kappa,kappa,kappa))
    theta = scale(I,w(*(add(x[j],scale(I,x[j+3])) for j in range(3))))
    real = {k:re(v) for k,v in theta.items() if re(v)!=0}
    imag = {k:im(v) for k,v in theta.items() if im(v)!=0}
    omega = w(*x[:3])
    Ah = inner(0,omega)
    Av = add(inner(0,imag),scale(-1,Ah))
    assert Av==scale(-1,w(x[4],x[5]))
    assert w(omega,x[3],Av)==vol and w(real,imag)==scale(4,vol)
    assert ip(Ah,Ah)==ip(Av,Av)==1 and ip(Ah,Av)==0
    for a0 in (imag,real):
        for j in range(6):
            for l in range(6):
                assert ip(inner(j,a0),inner(l,a0))==2*int(j==l)
    def trace(a):
        return add(*(inner(j+3,inner(j,a)) for j in range(3)))
    assert not trace(omega) and not trace(imag)
    # For a unit real Fourier covector, D, D_c have symbol i times exterior
    # multiplication. Their adjoints have symbol -i times contraction.
    for deg in range(7):
        for indices in combinations(range(6),deg):
            a = {indices:1}
            assert trace(w(x[0],a))==add(w(x[0],trace(a)),inner(3,a))
            assert trace(w(x[3],a))==add(w(x[3],trace(a)),scale(-1,inner(0,a)))
    D,Dc = (scale(I,x[j]) for j in (0,3))
    def dstar(a):
        return scale(-I,inner(0,a))
    def dcstar(a):
        return scale(-I,inner(3,a))
    assert dstar(kappa)==scale(-1,Dc) and dcstar(kappa)==D
    assert trace(w(D,Dc))=={():-1}
    L0 = add(kappa,w(D,Dc))
    assert not dstar(L0) and not dcstar(L0)
    assert trace(L0)=={():2}
    a = {k:t for k,t in zip(combinations((1,2,4,5),2),symbols("a:6"))}
    b = {(j,):t for j,t in zip((1,2,4,5),symbols("b:4"))}
    X = add(w(D,a),w(D,Dc,b))
    assert trace(X)==add(w(D,trace(a)),scale(-1,b))
    # For real quadratic norms conjugate the first argument of the Fourier pairing.
    def herm(u,v):
        return expand(sum(t.subs(I,-I)*v.get(k,0) for k,t in u.items()))
    error = add(scale(R(1,2),w(D,L0,trace(a))),w(D,Dc,b))
    assert herm(X,error)==herm(error,error)
    assert expand(herm(trace(X),trace(X))-herm(error,error)-herm(trace(a),trace(a))/2)==0
    c,h,G,z,rho = symbols("c h G z rho")
    g = 4*c+2*h
    # The cross term 12*c*h integrates to zero, since h=G' and both endpoint values vanish.
    assert expand(g**2-2*c*g+4*c**2-2*h**2-12*c*h-12*c**2-2*h**2)==0
    W = c/(rho*z)
    E = -2*G/rho-W
    assert simplify((W-E)/2-(G+c/z)/rho)==0


check_coclosed_primitive_space()

def check_exact_four_sweep():
    """Interval cylinders, Sections 203-217. Angular increment, pairing, projection."""
    from sympy import symbols, expand, simplify, Rational
    from itertools import combinations
    # Check the independent uniform displacement in finite cyclic groups of odd order.
    for half in range(1,10):
        n = 2*half+1
        for h in range(n):
            pairs = {(q, (r-q-h+half)%n-half) for q in range(n) for r in range(n)}
            assert len(pairs)==n*n
            for j in range(n):
                shifted = {((q+j*w)%n,w) for q,w in pairs}
                assert all(sum(w for u,w in shifted if u==k)==0 for k in range(n))
    # Real frame e, u1, u2, n, Ju1, Ju2. The W-orientation is negative.
    w,inner = exterior_product,contraction
    V4 = {(0,1,2,3):1}
    F = {p:s for p,s in zip(combinations(range(6),2),symbols('b:15'))}
    def component(j,k):
        return F.get((j,k),0)-F.get((k,j),0)
    def pairing(j,k):
        # R uk = -J uk. Divide by minus the ordered 6-volume.
        val = w(inner(j,V4),{(k+3,):-1},F)
        return -val.get(tuple(range(6)),0)
    for j in range(4):
        assert pairing(j,1)==component(j,5)
        assert pairing(j,2)==-component(j,4)
    tr = sum(component(j,j+3) for j in range(3))
    assert expand(pairing(2,1)-pairing(1,2)+component(0,3)-tr)==0
    a,b,L,Q,tau = symbols('a b L Q tau',positive=True)
    assert simplify((a/b**4*tau/L).subs(tau,b/a)-1/(L*b**3))==0
    assert simplify((a*b/tau/b**4).subs(tau,b/a)-a*a/b**4)==0
    assert Rational(2,3)**2+2*Rational(1,3)**2==Rational(2,3)
    assert 2*(Rational(1,2)**2*4)==2


check_exact_four_sweep()

def check_area_at_different_heights():
    """Interval cylinders 218-225. Derivatives are in m except for the Hessian check."""
    from sympy import symbols, diff, simplify, Rational, Function
    Q = Rational
    rho,L = symbols("r l",positive=True)
    T = rho*L
    assert simplify(((rho/L)**2)**Q(3,7)*(T**Q(3,2))**Q(4,7)-rho**Q(12,7))==0
    assert simplify(((rho/L)**2)**Q(1,2)*T-rho**2)==0
    t = symbols("t",real=True)
    r = Function("r")(t)
    H = diff(r,t)/r**2
    assert simplify(-diff(H,t)-3*r*H**2+diff(r**2,t,2)/(2*r**3))==0
    assert sum(u**2 for u in [-1,1,Q(1,2),Q(1,2),-Q(1,2),-Q(1,2)])==3
    a,b = symbols("a b",positive=True)
    assert simplify(2*(b**3-a**3)/(3*(b**2-a**2))-2*(a**2+a*b+b**2)/(3*(a+b)))==0
    u,d,z = symbols("u d z",real=True)  # v', v'', (log J)'
    from_area = d + u**2 + (u**2 + (2*z-u)**2)/2
    from_change = (2*u-z)*(u-z)+d+z*(u+z)
    assert simplify(from_area-from_change)==0
    m = symbols("m",positive=True)
    # Endpoint equality models with exponents 1/2 and 2/3.
    for p in [Q(1,2),Q(2,3)]:
        T = m**p
        J = m**(1-p)/(1-p)
        assert simplify(diff(J,m)*T-1)==0
        assert simplify(from_area.subs({u:p/m,d:-p/m**2,z:(1-p)/m}))==0


check_area_at_different_heights()

def check_horizontal_and_angular_averages():
    """Interval cylinders 226-237. Wedge signs, the translated kernel, cutoff identities."""
    from sympy import symbols, diff, simplify, expand, Function
    w = exterior_product
    x = [{(i,):1} for i in range(6)]
    vol = {tuple(range(6)):-1}
    n = x[3]
    Ah,Av = w(x[1],x[2]),w(x[5],x[4])
    omega,B = w(x[0],Ah),w(x[0],Av)
    assert w(omega,n,Av)==vol
    assert w(Ah,n,B)=={tuple(range(6)):1}
    a,b = symbols("a b")
    test = exterior_sum({k:a for k in Ah},{k:b*v for k,v in Av.items()})
    assert w(omega,n,test)[tuple(range(6))]==-b
    assert w(Ah,n,w(x[0],test))[tuple(range(6))]==b
    r,s,L,W = symbols("r s L W",positive=True)
    K = r**2/(W*s**3)
    assert simplify(K*s**2*s-r**2/W)==0
    assert simplify(K*s**3*s-r**2*s/W)==0
    m = symbols("m",real=True)
    rho = Function("rho")(m)
    ell = Function("ell")(m)
    T = rho*ell
    Z = Function("Z")(m)
    Y = Z/rho
    assert simplify(T*diff(Y/ell,m) - (diff(Z,m)-diff(T,m)*Z/T))==0
    H = Function("H")(m)
    f = Function("f")(m)
    integrand = 3*diff(H,m)*f+diff(H,m)*diff(f,m)*Z+diff(H,m,2)*f*Z
    assert expand(integrand-diff(diff(H,m)*f*Z,m)-diff(H,m)*(3-diff(Z,m))*f)==0


check_horizontal_and_angular_averages()

def check_strip_quaternionic_blocks():
    """Interval cylinders 238-248. Bracket, powers, orientation and constrained angular planes."""
    from sympy import Matrix, eye, diag, symbols, simplify, zeros, trace, expand
    from itertools import combinations
    a,b,c,r,s,t = symbols("a b c r s t")
    M = Matrix([[a,r,s],[r,b,t],[s,t,c]])
    def dotbr(u,v):
        return v.cross(M*u) - u.cross(M*v)
    for u,v in combinations(eye(3).columnspace(),2):
        assert dotbr(u,v)==(M-trace(M)*eye(3))*u.cross(v)
    for j in range(3):
        # ad(e_j) on the two remaining directions after diagonalization.
        d = [a,b,c]
        L = diag(*d)
        S = Matrix.hstack(*(L*eye(3)[:,j].cross(v) for v in eye(3).columnspace()))
        assert trace(S*S)==-2*d[(j+1)%3]*d[(j+2)%3]
    h,q = symbols("h q")
    B = diag(-1,1,1,-1)*h*q
    assert trace(B)==0 and trace(B*B)==4*h**2*q**2
    def skew(pairs):
        out = zeros(4)
        for i,j,sign in pairs:
            out[j,i],out[i,j] = sign,-sign
        return out
    I1 = skew([(0,1,1),(2,3,1)])
    I2 = skew([(0,2,1),(1,3,-1)])
    I3 = skew([(0,3,1),(1,2,1)])
    assert I1*I2==I3
    assert I1*B+B*I1==I2*B+B*I2==zeros(4)
    I = r*I1+s*I2+t*I3
    F = I*B+B*I
    assert F[3,0]==-2*h*q*t and F[2,1]==2*h*q*t
    assert trace(F.T*F)/2==8*h**2*q**2*t**2
    w = exterior_product
    form = {(i,j):F[j,i] for i,j in combinations(range(4),2)}
    assert w(form,form)=={(0,1,2,3):-8*h**2*q**2*t**2}
    angular = r*eye(4)[:,1]+s*eye(4)[:,3]
    assert Matrix.hstack(angular,I2*angular).extract([1,3],[0,1]).det()==-r**2-s**2
    r,u,s,t,v = symbols("r u s t v",positive=True)
    assert simplify((r*u*s*t*v)/(u*s)**2-r*t*v/(u*s))==0
    for mask in range(8):
        runs = [1]
        for j in range(3):
            if mask&(1<<j):
                runs.append(1)
            else:
                runs[-1]+=1
        if runs[0]<=3 and (runs[0]!=1 or runs[1]<=2):
            assert mask&6


check_strip_quaternionic_blocks()

def check_triple_torus_curvature():
    # Sections 249--259.  The basis is e,n,a,w1,z,w3.
    r,u,v,d = symbols("r u v d",positive=True)
    V = r*u**3*v
    assert simplify((d/V)*(u*v)**3-d*v**2/r)==0
    b,delta = u/r,v/u
    assert simplify(d*r*(b*delta)**2-d*v**2/r)==0
    assert simplify((b/delta)**2*d*v**2/r-d*r*b**4)==0
    assert simplify(V/(r*u)**2-u*v/r)==0
    C01,C03,C13 = symbols("C01 C03 C13")
    Cform = {(1,3):C01,(1,5):C03,(3,5):C13}
    K = {(0,1):1,(2,3):1,(4,5):1}
    phi = {(2,5):1,(3,4):1}
    x = {(0,2):1}
    volume = tuple(range(6))
    assert exterior_product(x,Cform,K)=={volume:-C01}
    assert exterior_product(x,Cform,phi)=={volume:-C03}
    assert exterior_product(x,{(1,):1},{(3,5):1},{(4,):1})=={volume:1}
    k,j,l = symbols("k j l")
    b01,b12 = symbols("b01 b12")
    B01,B12 = symbols("B01 B12")
    b20,B20 = k-b01-b12,k-B01-B12
    assert expand((b01-B01)+(b12-B12)+(b20-B20))==0
    # Difference of two local connection forms on the threefold overlap.
    assert expand((j+(b01+b12))-(j+b12)-b01)==0
    assert expand((l-b20)-(l+b12)-b01+k)==0


check_triple_torus_curvature()

def check_distribution_and_slopes_on_a_strip():
    # Sections 260--274, in the basis a, I1*a, I2*a, I3*a.
    from sympy import Matrix, eye, zeros, trace
    x,y,z = symbols("x y z")
    B = Matrix([[x,y,0,z],[y,-x,z,0],[0,z,x,-y],[z,0,-y,-x]])
    I1 = Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
    I2 = Matrix([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]])
    I3 = I1*I2
    assert B.T==B and trace(B)==0
    assert B*I2==I2*B
    assert B*I1+I1*B==B*I3+I3*B==zeros(4)
    assert B**2==trace(B**2)*eye(4)/4
    q,h = symbols("q h",positive=True)
    B0 = B.subs({x:-q*h,y:0,z:0})
    E = B0*I2+I2*B0
    assert E[2,0]==E[3,1]==-2*q*h
    U,s = symbols("U s",positive=True)
    for k in range(12):
        G = U**(k+1)
        assert simplify(2*diff(G,U)+U*diff(G,U,2)-(k+1)*(k+2)*U**k)==0
        assert integrate(2*s*s**k,(s,0,1))==R(2,k+2)
    r,u,v,d,B4 = symbols("r u v d B4",positive=True)
    V = r*u**3*v
    b,delta = u/r,v/u
    assert simplify(r*b**2/delta-u**3/(r*v))==0
    assert simplify((b**4*r**4*V**(-R(2,3)))**3-(u**3/(r*v))**2)==0
    h0 = (b*B4)**(-R(1,3))
    assert simplify((b/h0)**2-h0*b**3*B4)==0
    assert simplify((b/h0)**3-b**4*B4)==0
    assert simplify((d*v**2/r)*(u**3/(r*v))**2-d*r**3*b**6)==0


check_distribution_and_slopes_on_a_strip()

def check_two_tori_on_the_strip():
    # Sections 275--288. Basis e,n,a,w1,w2,w3.
    from sympy import Matrix
    r,u,t,v,d = symbols("r u t v d",positive=True)
    V = r*u**2*t*v
    assert simplify((u*v)**3*d/V-d*u*v**2/(r*t))==0
    assert simplify((t*v)**3*d/V-d*t**2*v**2/(r*u**2))==0
    assert simplify((u*t)**3*d/V.subs(v,t)-d*u*t/r)==0
    b,delta = u/r,t/u
    assert simplify((b**4*r**4*V.subs(v,t)**(-R(2,3)))**3-(u**4/(r*t**2))**2)==0
    assert simplify(d*u*t/r*(r/u)**2*(u/t)-d*r)==0
    assert simplify((r/u)**3*r**(-R(3,2))-r/u/(u**2/r**R(1,2)))==0
    assert simplify(b*r/delta-u**2/t)==0
    e,a,n,p,q,s = [{(j,):1} for j in (0,2,1,3,4,5)]
    K = {(0,1):1,(2,3):1,(4,5):1}
    w = exterior_product
    assert w(e,a,n,p,K) and not w(e,a,p,s,K)
    assert w(e,a,p,n,K) and not w(e,a,p,q,K)
    h,x,y = symbols("h x y")
    theta = {(4,):x,(1,):y}
    omega = w(q,n)
    dZ = {(2,4):-2*h,(3,5):-2*h}
    c = {(3,5):2*h*x}
    assert exterior_sum(w(e,a,theta,dZ,n),w(e,a,c,omega))=={}
    P,Q = symbols("P Q")
    D = Matrix([P,Q,0])
    assert D.cross(Matrix([0,0,1]))==Matrix([Q,-P,0])
    # For nonzero h and D not parallel to n, [V,B] is the w2 line.
    assert w(e,a,{(1,):P,(3,):Q},q,{(3,5):1})=={tuple(range(6)):P}


check_two_tori_on_the_strip()

print("Auxiliary equalities and finite checks passed.")
