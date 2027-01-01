"""2027-01-01 v1.6. Exact identities, bounds and examples for papers/cover-cubic.tex."""
from itertools import combinations_with_replacement, count, product
from math import gcd, lcm, prod
from sympy import Matrix, Poly, ZZ, diff, symbols


def monomials(values, degree):
    for factors in combinations_with_replacement(values, degree):
        yield prod(factors)


def certificate(f, variables):
    """First feasible N, with a denominator c, not necessarily the least one."""
    b = [Poly(diff(f, t) / 3, *variables, domain=ZZ).as_expr() for t in variables]
    assert (sum(t * v for t, v in zip(variables, b)) - f).expand() == 0
    for n in count(3):
        terms = [Poly(x * y, *variables, domain=ZZ)
                 for x in monomials(variables, n - 3) for y in monomials(b, n)]
        target = Poly(f**(n - 1), *variables, domain=ZZ)
        powers = sorted(set(target.monoms()).union(*(p.monoms() for p in terms)))
        matrix = Matrix([[p.coeff_monomial(t) for p in terms] for t in powers])
        rhs = Matrix([target.coeff_monomial(t) for t in powers])
        try:
            v, params = matrix.gauss_jordan_solve(rhs)
        except ValueError:
            continue
        v = v.subs(dict.fromkeys(params, 0))
        c = lcm(*(int(t.q) for t in v))
        coeffs = [int(t * c) for t in v]
        check = sum((p.mul_ground(j) for j, p in zip(coeffs, terms)), target.zero)
        assert (check.as_expr() - target.as_expr() * c).expand() == 0
        for point in product(range(-2, 3), repeat=len(variables)):
            subs = dict(zip(variables, point))
            a = abs(int(f.subs(subs)))
            if a:
                m = a // gcd(a, *(int(y.subs(subs)) for y in b))
                assert c * m**n % a == 0
        return n, c


if __name__ == "__main__":
    x, y, z = symbols("x y z")
    for f in (5*x**3, 6*x*y*z, x**3+y**3, (x+y)**3, 3*x*x*y, x**3-3*x*y*y,
              x**3+y**3+z**3-3*x*y*z):
        n, c = certificate(f, sorted(f.free_symbols, key=str))
        print(f, "N =", n, "c =", c)
        if f == 5*x**3:
            assert (n, c) == (3, 5)
    # Descent arithmetic for the free quintic quotient.
    a, chi, k, q = 5, 5, 5, 25
    g = gcd(a, chi)
    assert q % k**2 == g**2 % q == 0
    assert k**3 * a == q * a**2 and q == a**2

    # Lemma 5.2. Write a,b,c,d for P(LLL), P(LLE), P(LEE), P(EEE).
    a, b, c, d, t = symbols("a b c d t")
    p = a - t*b - t**2*c + t**3*d  # P(L+tE, L-tE, L-tE)
    assert (p.subs(t, 1) + p.subs(t, -1) - 2*(a-c)).expand() == 0

    # Equivariant determinant and absolute order bounds in Sections 8-9.
    C0 = 1600
    R0 = 48*C0
    large = 96*C0**2
    universal = 6*10**10
    assert large <= universal and 10*R0**2+36 < universal
    assert 1000*universal**3 < (5*10**17)**2
    assert 49*large**3 < (3*10**13)**2
    assert 81*243*8000 < 2*49*(243*8000-64)
    assert large < 2*R0**4
    # Pullback of the polarization and c_2, and diameter scaling.
    q, k, d, c, D = symbols("q k d c D", positive=True)
    a = q*d/k**3
    c_up = q*c/k
    assert (c_up**3/a-q**2*c**3/d).expand() == 0
    assert ((D**4*c)**3/d - (D**6/q)**2 * c_up**3/a).expand() == 0
    print("Cover normalization and order estimates passed.")

    # Rank two. Eliminate p=A E^2 and eta=E^3, with B=A+tE and B^2 E=0.
    from sympy import Rational, cancel
    a, n, s = symbols("a n s", positive=True)
    mu = n/2
    z = s/4
    t = z/mu
    eta = -2*a*n**3*(s+3)/(s*(3*s+8))
    p = (eta+2*a*mu**3)/(3*mu)
    assert cancel(a*mu+2*t*p+t**2*eta) == 0
    assert cancel(eta+a*mu**3*(3+4*z)/(z*(2+3*z))) == 0
    volume = a+3*t*a*mu+3*t**2*p+t**3*eta
    assert cancel(volume-2*a*(1+z)**3/(2+3*z)) == 0
    assert cancel((t+1/n)*n-(1+2*z)) == 0
    assert cancel(a*mu+t*p-(a*mu-t**2*eta)/2) == 0
    assert 4*(2+3/8**Rational(1, 2)) < 14
    assert 3*(s+3)-(3*s+8) == 1
    for j in range(1, 10001):
        den = j*(3*j+8)
        assert gcd(j+3, den) == gcd(3, j)
        # The least positive integer U=a n^3 allowed by integrality alone.
        U = den//gcd(2*(j+3), den)
        neg_cube = 2*U*(j+3)//den
        assert j*j < 2*U and 9*neg_cube**2 > 2*U
    print("Two exceptional divisors: identities and denominator checks passed.")

    # Sections 14-17. Symmetry of T, then the two possible intersection tables.
    P, x, y, de, p = symbols("P x y delta p")
    star = p + de
    diff_xy = star*x-de*P-2*P*y+y*y
    diff_yx = star*y-de*P-2*P*x+x*x
    assert (diff_xy-diff_yx-(x-y)*(star+2*P-x-y)).expand() == 0
    assert (diff_xy.subs(y, 2*P+star-x)
            - (star*(2*P+star)-de*P-x*(2*P+star-x))).expand() == 0
    m, z = symbols("m z", positive=True)
    mu, de = n/m, 1/z
    p = (m-de**2)/(m+1+2*de)
    assert cancel((p+de)**2 - (m-p)*(1-p)) == 0
    P, x = (m-p)/(m-1), (m+de)/(m-1)
    mixed = 2*P*x-x*x
    assert cancel(mixed-((p+de)*x-de*P)) == 0
    diag = p**2-(p+de)**2
    assert cancel(diag+(2*m*z+m+1)/(z*((m+1)*z+2))) == 0
    assert cancel(1+3*z+3*p*z**2+diag*z**3
                  -(z+1)**2*(m*z+2)/((m+1)*z+2)) == 0
    u = 2*m*z
    assert cancel(-m*mu**3*diag-4*n**3*(u+m+1)/(u*((m+1)*u+4*m))) == 0
    assert cancel(diag.subs(m, 2)+(3+4*z)/(z*(2+3*z))) == 0
    # Asymmetric three-cycle. x,y are the two normalized intersections.
    x = symbols("x")
    y = 3+de-x
    p = (2*x*y-3*de-2*de**2)/(3*(2+de))
    P = (3-p)/2
    diag = p**2-(p+de)**2
    assert cancel((p+de)*x-de*P-2*P*y+y*y) == 0
    assert cancel(diag+(4*x*y*z**2-1)/(3*z**2*(2*z+1))) == 0
    assert cancel((1+z*p-diag*z**2*(3*z+1)).subs(x, 0)) == 0
    print("Symmetric orbit and asymmetric cycle identities passed.")

    # A reduced singular center (Brown--Wemyss, Proposition 9.14).
    # R=C[[s^3,s^4,s^5]] over C[[t]], t=s^3. Columns of M in R^2.
    from itertools import combinations
    from sympy import hessian
    s, t, x, y = symbols("s t x y")
    f = (t*y-x**2, t*t*x-y**2, t**3-x*y)
    g = t**5-3*t**2*x*y+t*x**3+y**3
    subs = {t: s**3, x: s**4, y: s**5}
    assert all(p.subs(subs).expand() == 0
               for p in (*f, g, *(diff(g, z) for z in (t, x, y))))
    assert hessian(g, (x, y)).det().subs(subs).expand() == 27*s**12
    basis = (0, 4, 5)

    def coordinates(p):
        coords = [0, 0, 0]
        for (degree,), coefficient in Poly(p, s).terms():
            if not coefficient:
                continue
            j = degree % 3
            assert degree >= basis[j]
            coords[j] += coefficient*t**((degree-basis[j])//3)
        return Matrix(coords)

    def valuation(poly):
        return min(k for (k,), coeff in Poly(poly, t).terms() if coeff)

    gram = Matrix(3, 3, lambda i, j: 3*coordinates(s**(basis[i]+basis[j]))[0])
    assert valuation(gram.det()) == 6
    columns = []
    for p in f:
        for b in basis:
            columns.append(Matrix.vstack(*[coordinates(s**b*diff(p, z).subs(subs))
                                           for z in (x, y)]))
    J = Matrix.hstack(*columns)
    minors = [J[:, choice].det() for choice in combinations(range(9), 6)]
    assert min(valuation(value) for value in minors if value) == 7

    # The two transverse types on a plane cusp, y=0 and x^2=t^(2k+1).
    for k in range(1, 7):
        h = x**2-t**(2*k+1)
        subs = {t: s**2, x: s**(2*k+1), y: 0}
        d0 = 2*k+1
        assert hessian(y*y+h*h, (x, y)).det().subs(subs) == 16*s**(2*d0)
        assert diff(y*y+h**3, x, 3).subs(subs) == 48*s**(3*d0)
    # Elimination of p in the estimate for -E^3.
    p, ch = symbols("p ch")
    neg_cube = 6*(p-1)+ch/2
    assert (18+7*ch/2-neg_cube-6*(neg_cube-7*p+10)).expand() == 0
    print("Trace discriminant, differential length and transverse derivative checks passed.")

    # A rank-independent bound for the common mixed product, Section 22.
    m, z, e = symbols("m z e", positive=True)
    de = 1/z
    p = (m-de**2)/(m+1+2*de)
    P, X = (m-p)/(m-1), (m+de)/(m-1)
    b = 2*P*X-X**2
    u = (p+de)**2-p**2
    ell = e*z*X
    assert cancel(u*ell**2-b*e*(2*ell+e)) == 0
    assert cancel(((m**2-1)*b-u)/m**2-1) == 0
    assert cancel((m-1)/(1+m*z)-e/ell) == 0
    for degree in [1, 2]:
        for length in range(1, 10001):
            assert gcd(length**2, degree*(2*length+degree)) <= degree**3
            assert degree*(2*length+degree) <= 8*length**2
    assert (18+21*10**10)**2 < 2*(2*10**11)**2
    print("Four-divisor volume and mixed intersection checks passed.")

    # Volume on the nef boundary and c2 of the invariant polarization, Section 23.
    C1, L0 = 8000, 400000
    assert 123*12*1000 < 245*C1 and 48*C1 < L0
    assert 48**2*2**3 < L0**2
    assert max(96*C1**2*L0, 96*1600**2*L0, 10*76800**3+36) < 5*10**15
    print("Nef boundary constants passed.")

    # Moving to a marked model and rescaling the jet count, Section 24.
    assert 200**2 > 48**2*2**3 and 200*9 < 10**9
    assert 4*200 <= 2000
    assert 123*2000*1000 < 245*(2*10**6) and 48*(2*10**6) < 10**9

    # Cyclic Hessian and tight frame, Section 25.
    t, x, y, L = symbols("t x y L")
    G = t**3-3*t*(x**2+y**2)+L*(x**3-3*x*y**2)
    form = hessian(G, (t, x, y))/6
    assert (form.det()-G-(4-L**2)*t*(x**2+y**2)).expand() == 0
    de = symbols("delta", positive=True)
    y = 3+de-x
    p = (2*x*y-3*de-2*de**2)/(3*(2+de))
    assert cancel(de**2+x**2+y**2-3-3*(2+de)*(1-p)) == 0
    assert cancel(p.subs(x, (3+de)/2)-(3-de**2)/(2*(2+de))) == 0

    # The full ternary cubic in the basis of exceptional divisors, Section 26.
    x, y, u = symbols("xi eta u", positive=True)
    A, B, C = symbols("A B C")
    R, S = u*(x*x-y)/(x*y-1), u*(y*y-x)/(x*y-1)
    b, bp, mixed = R*y/4, S*x/4, (R*x+S*y)/8
    assert cancel(u*x-4*b-S) == cancel(u*y-4*bp-R) == 0
    assert cancel(u*u-R*S-u*u*(x**3+y**3-3*x*y+1)/(x*y-1)**2) == 0
    G = (-u*(A**3+B**3+C**3)
         + 3*b*(A*A*B+B*B*C+C*C*A) + 3*bp*(A*A*C+B*B*A+C*C*B)
         + 6*mixed*A*B*C)
    assert cancel(diff(G, A)/3-(-2*A+x*B+y*C)*(2*u*A+S*B+R*C)/4) == 0
    assert cancel(G.subs({A: 1, B: 1, C: 1})
                  - 3*u*(x+y-2)**2*(x+y+1)/(4*(x*y-1))) == 0
    path = G.subs({A: 1, B: t, C: 1})
    assert cancel(diff(path, t)-3*(x+y-2*t)*(2*u*t+R+S)/4) == 0
    tail_poly = 3*x**3-5*x*x*y+6*x*x+x*y*y-8*x*y+8*x-4*y+8
    assert cancel(path.subs(t, (2-y)/x)
                  - u*(x+y-2)**2*tail_poly/(4*x**3*(x*y-1))) == 0
    print("Movable boundary, cyclic Hessian, integrality and segment identities passed.")
