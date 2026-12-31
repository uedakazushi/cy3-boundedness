"""Li I and II v1: exact polynomial and finite checks. Run with Python 3 + sympy."""
from sympy import Matrix, Rational as Q, symbols, expand, simplify, hessian, binomial, summation
from itertools import combinations_with_replacement

def check(label, *differences):
    for d in differences:
        assert simplify(d)==0, (label, d)
    print("OK", label)

x,y,z,A,B,C = symbols("x y z A B C")
f=expand((x*A+y*B+z*C)**3*(2*A+2*B+3*C)).coeff(A,1).coeff(B,1).coeff(C,2)
check("I Ex 1.3",f-6*z*(3*x*y+(x+y)*z), f-z*(3*x+z)*(6*y+2*z)+2*z**3)
s,u,v,b=symbols("s u v b")
G=s*u*v+b*s**3
check("I secant Hessian", (hessian(G,(s,u,v))/2).det()-s*(u*v-3*b*s**2)/4)
pairs=set()
choices=[]
for a in range(7,10):
    for count in range(3):
        for weights in combinations_with_replacement([1,2],count):
            if sum(weights)>a-7: continue
            pair=(a-sum(t**3 for t in weights),12-2*a+2*sum(weights))
            pairs.add(pair)
            if pair in [(1,-2),(8,-4)]:
                choices.append((a, weights, pair))
assert pairs=={(1,-2),(7,-2),(8,-4),(9,-6)}
assert sorted(choices)==[(8,(),(8,-4)),(9,(1,),(8,-4)),(9,(2,),(1,-2))]
print('OK I (5), Lemma 8.5', choices)
q=symbols("q")
def rr(j,d,a,c,T2V):
    t=Q(j,d)
    return t*t*T2V/2-t**3*a/6-t*c/12
check("I Prop 8.8 plane",*(rr(j,3,9,-6,0)-r for j,r in enumerate([0,Q(1,9),-Q(1,9)])))
check("I Prop 8.8 ruling",rr(1,2,8,-4,-2*q)+q/4)
e3,he2,h3,t=symbols("e3 he2 h3 t")
def cubic(alpha): return alpha**3*e3+3*t*alpha**2*he2+t**3*h3
check("I Lemmas 7.1 and 8.10", (cubic(Q(1,4))-cubic(-Q(3,4)))/6-Q(7,96)*e3+t*he2/4)
# II Sec. 35: H restricted to span(a,pi b,pi d); Z=(p,s,v).
p,eta,delta=symbols('p eta delta')
Gram=Matrix([[0,eta,1],[eta,A,B],[1,B,C]])
H=Matrix([x,1,eta])
Z=Matrix([p,s,v])
D=(H.T*Gram*Z)[0]/(2*eta)
p0=delta-((x+B+A/eta)*s+(x+B+eta*C)*v/eta)/2
check("II (35.2), (35.3)",D.subs(p,p0)-delta,(Z.T*Gram*Z)[0].subs(p,p0)
-2*delta*(eta*s+v)+(x+B)*(eta*s*s+v*v/eta)+(2*x+A/eta+eta*C)*s*v)
Gram=Matrix([[0,eta,y],[eta,0,1],[y,1,C]])
H=Matrix([1,y,eta])
p0=delta-s/y-(1/eta+C/(2*y))*v
check("II Sec. 37", (H.T*Gram*Z)[0].subs(p,p0)-2*y*eta*delta,
      (Z.T*Gram*Z)[0].subs(p,p0)-2*delta*(eta*s+y*v)
      +2*eta*s**2/y+2*y*v**2/eta+(2+C*eta/y)*s*v)
r,n,X,w=symbols("rho n X w")
# Restrict to one transverse coordinate. Polarize cubic to recover mixed terms.
U=x+w*t
V=y-w*n
m=expand(6*U*V*(eta+w*v)-3*(U+r*V)*(X+w*z)**2)
check("II Sec. 45 endpoint part of three polarizations",
  m.coeff(w,1)/3-(2*(y*t-x*n)*eta+2*x*y*v-(t-r*n)*X**2-2*(x+r*y)*X*z),
  m.coeff(w,2)/3-(-2*n*t*eta+2*v*(y*t-x*n)-(x+r*y)*z**2-2*(t-r*n)*X*z),
  m.coeff(w,3)-(-6*n*t*v-3*(t-r*n)*z**2))
d,h=symbols("d h")
check("II Sec. 46 final inequality expansion",d*(d+h)**2-d**3-2*h*d**2-d*h**2)
i,N=symbols('i N',integer=True,positive=True)
check("X. Li Prop 2.6 jet ranks",summation((N-i)*(i+2)*(i+1)/2,(i,0,N-1))-N*(N+1)*(N+2)*(N+3)/24)
