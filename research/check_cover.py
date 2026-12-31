"""2026-12-31 v1.1. Exact examples for papers/cover-cubic.tex, sections 2–3 and 5."""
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
