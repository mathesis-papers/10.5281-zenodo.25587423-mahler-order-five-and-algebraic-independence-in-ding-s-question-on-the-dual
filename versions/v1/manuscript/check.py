"""Exact finite calculations for the dual mod-2 Stern series."""
from sympy import Matrix, Symbol, Poly, zeros

x = Symbol('x')
N = Matrix([[1, 2*x**3, 0, 2*x**3, -2*x],
            [1, 1, 0, x, 0],
            [-1, 0, 1+x+x**2, 0, 2*x+2*x**2],
            [0, x, 0, 0, 0],
            [0, x**2, 0, x**2, 0]])
a = Matrix([[0, x, x, x, 2*x]])
assert N.det().expand() == (2*x**4*(1+x+x**2)).expand()
b = [0, 1]
for n in range(2, 514):
    u = b[n//2]
    b.append(u if n%2 == 0 else u + b[n//2 + 1 - u%2])
U = []
for u, v in zip(b, b[1:]):
    if u%2 and v%2 == 0:
        assert v == 2*u
    U.append([[u,v,0,0,0], [0,0,v,0,0], [0,0,0,v,0], [0,0,0,0,u]][
        {(0,1):0,(0,0):1,(1,1):2,(1,0):3}[u%2,v%2]])
for n in range(513):
    vec = zeros(5,1)
    for j in range(4):
        if n>=j and (n-j)%2 == 0:
            vec += N.applyfunc(lambda z:z.coeff(x,j))*Matrix(U[(n-j)//2])
    assert list(vec) == U[n]
    assert (a.subs(x,1)*Matrix(U[n-1]))[0] == b[n] if n else b[n]==0
indices = [n for n in range(22) if n not in (14,19)]
T = Matrix([[U[n-j][i] if n>=j else 0 for j in range(4)
             for i in range(5)] for n in indices])
assert T.det(method="bareiss") == -98304
R = a
for s in range(5):
    R = (R*N.subs(x,x**(2**s))).applyfunc(lambda z:z.expand())
    R = R.col_join(a.subs(x,x**(2**(s+1))))
    if s == 3:
        print("R4(1)", R.subs(x,1))
        assert R.subs(x,1).det() == 6
p = []
for i in range(6):
    minor = R.copy()
    minor.row_del(i)
    p.append(Poly((-1)**i * minor.det(method='domain-ge'),x))
assert p[5].eval(1) == -36 and p[0].eval(1) == 6
for col in range(5):
    assert sum(p[i]*Poly(R[i,col],x) for i in range(6)).is_zero
residual = [0]*513
for i,pol in enumerate(p):
    for (j,),c in pol.terms():
        for k in range(j,513,2**i):
            residual[k] += c*b[(k-j)//2**i]
assert not any(residual)
M = Matrix([[1,0,2,0],[1,1,0,1],[1,1,0,0],[0,1,0,0]])
d = x*x-x-2
w = Matrix([[x*x,x*d,2*x,d]])
for z in w*M-x*w:
    assert Poly(z,x).rem(Poly(x**3-x**2-3*x-2,x)).is_zero
print("det T = -98304; det R4(1) = 6")
print("p(1)", [q.eval(1) for q in p])
print("Degrees", [q.degree() for q in p])
print("Polynomial cofactor identity, coefficients 0 through 512 and cubic eigenvector verified.")

# S(x)/x has coefficient s(n+1). The last coordinate is the constant series.
s = [0, 1]
for n in range(2, 514):
    s.append(s[n//2] + (s[n//2+1] if n % 2 else 0))
Y = [row + [s[n+1], int(n == 0)] for n, row in enumerate(U)]
Z = Matrix([[Y[n-j][i] if n >= j else 0 for j in range(4)
             for i in range(7)] for n in range(28)])
assert Z.det(method="bareiss") == 2**26
g = p[0]
for q in p[1:]:
    g = g.gcd(q)
primitive = [q.exquo(g) for q in p]
assert g.degree() == 95
assert [q.degree() for q in primitive] == [67, 67, 70, 72, 82, 82]
print("det Z = 67108864, gcd degree = 95")
print("Primitive degrees", [q.degree() for q in primitive])
assert [t**3-1000*t**2-3000000*t-2000000000 for t in (2511,2512)] == [-5962169,4937728]

