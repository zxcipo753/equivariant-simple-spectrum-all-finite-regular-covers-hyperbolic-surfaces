"""Finite examples and consistency checks for equivariant Laplace spectra.

Run with OMP_NUM_THREADS=1 python3 -B verify.py. Python 3.8 or newer suffices.
No numerical experiment here establishes an analytic or genericity claim.
"""
import cmath
import math
from fractions import Fraction as F
from itertools import product, permutations, combinations
from math import prod, cosh, asin, asinh, sin, cos, sqrt, pi

if not __debug__:
    raise SystemExit("Assertions must be enabled")


def power_product(op, unit, seq):
    r = unit
    for x in seq:
        r = op(r, x)
    return r


def perm(x, y):
    return tuple(x[j] for j in y)


# Signed quaternion units 1, i, j, k encoded as 1, 2, 3, 4.
def quat(x, y):
    table = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
    return (1 if x*y > 0 else -1) * table[abs(x)-1][abs(y)-1]


def sgn(p):
    return (-1)**sum(x > y for i, x in enumerate(p) for y in p[i+1:])


def signchar(s, t):
    return lambda x: (1, s, t, s*t)[abs(x)-1]


def det(m):
    if not m:
        return 1
    return sum((-1)**j * v * det([r[:j] + r[j+1:] for r in m[1:]])
               for j, v in enumerate(m[0]) if v)


def check_poly(matrix, roots):
    # Match monic polynomials at d+1 points.
    d = len(matrix)
    assert d == len(roots)
    for z in range(d+1):
        assert det([[(i == j)*z - v for j, v in enumerate(row)]
                    for i, row in enumerate(matrix)]) == prod(z-r for r in roots)


def check(name, group, op, unit, a, b, irreps, slots, left_right):
    print(name)
    inv = {x: next(y for y in group if op(x, y) == unit) for x in group}
    assert all(op(inv[x], x) == unit for x in group)
    assert all(op(op(x,y), z) == op(x, op(y,z)) for x,y,z in product(group,repeat=3))
    seen = {unit}
    for _ in group:
        seen |= {op(x, y) for x in seen for y in [a,b]}
    assert seen == set(group)
    comms = [power_product(op,unit,[x,unit,inv[x],unit]) for x in (a,b)]
    assert comms == [unit]*2
    assert sum(c(unit)**2//d for _, d, c in irreps) == len(group)
    for i, (_,d,c) in enumerate(irreps):
        for j, (_,_,f) in enumerate(irreps):
            assert sum(c(x)*f(x) for x in group) == (i == j)*d*len(group)

    def phases(ch, x):
        vals, y = [ch(unit)], x
        while y != unit:
            vals.append(ch(y))
            y = op(y, x)
        n = len(vals)
        # Real characters. The imaginary parts of this DFT vanish.
        cosines = {1:[1], 2:[1,-1], 3:[1,F(-1,2),F(-1,2)], 4:[1,0,-1,0]}[n]
        out = []
        for k in range(n):
            m = F(sum(vals[j]*cosines[j*k % n] for j in range(n)),n)
            assert m.denominator == 1 and m >= 0
            out.extend([F(k,n)]*int(m))
        assert len(out) == ch(unit)
        return out

    full, red, multiplicities, characters = [], [], [], []
    for (label,d,c), roots, dims in zip(irreps,slots,left_right):
        dim = c(unit)
        assert len(roots)*d == dim
        multiplicities.append(len(roots))
        cols = [phases(c,x) for x in (a,b,comms[0])]
        characters.append((c(a), c(b), c(comms[0])))
        assert [v.count(0) for v in cols] == [d*dims[0],d*dims[1],dim]
        print(' ',label,'phases',*[','.join(map(str,v)) for v in cols],
              'fixed ranks',dims,'H',roots)
        # Independent trace check in each character to degree of reduced polynomial.
        terms = [a,inv[a],b,inv[b],b,inv[b]]
        for k in range(1,len(roots)+1):
            assert sum(c(power_product(op,unit,w)) for w in product(terms,repeat=k)) == d*sum(r**k for r in roots)
        full.extend(roots*dim)
        red.extend(6-r for r in roots)
    h = [[sum(op(x,t) == y for t in terms) for y in group] for x in group]
    check_poly(h,full)
    expected = {
        'S3': [(1,1,1),(-1,1,1),(0,-1,2)],
        'Q8': [(1,1,1),(1,-1,1),(-1,1,1),(-1,-1,1),(0,0,4)],
        'C3': [(1,1,1),(-1,2,2)]
    }
    assert characters == expected[name]
    print("  character columns a1,a2,c",characters)
    assert sorted(set(red)) == sorted(red)
    disc = prod((x-y)**2 for i,x in enumerate(red) for y in red[i+1:])
    print('  regular multiplicities', multiplicities,'full H', sorted(full))
    print('  reduced 6-H',red,'disc',disc)
    return disc


def character_checks():
    s3 = check("S3",list(permutations(range(3))),perm,(0,1,2),(1,0,2),(1,2,0),
               [("1",1,lambda x:1), ("sgn",1,sgn),
                ("std",1,lambda p:sum(j == x for j,x in enumerate(p))-1)],
               [[6],[2],[0,-4]], [(1,1),(0,1),(1,0)])
    q8 = check("Q8",[1,2,3,4,-1,-2,-3,-4],quat,1,2,3,
               [(str((s,t)),1,signchar(s,t)) for s,t in product([1,-1],repeat=2)]
               + [("H",4,lambda x:4*x if abs(x) == 1 else 0)],
               [[6],[-2],[2],[-6],[0]],[(1,1),(1,0),(0,1),(0,0),(0,0)])
    c3 = check("C3",list(range(3)),lambda x,y:(x+y)%3,0,1,0,
               [("1",1,lambda x:1), ("rot",2,lambda x:2 if x == 0 else -1)],
               [[6],[3]],[(1,1),(0,1)])
    assert (s3,q8,c3) == ((4*6*10*2*6*4)**2,(4*6*8*12*2*4*8*2*6*4)**2,9)
    print('Finite controls passed.')


def genus_two_check():
    """Exterior-square quotient in the genus-two example, over F_3."""
    vectors = list(product(range(3), repeat=4))
    e1, e2, e3, e4 = [tuple(int(i == j) for j in range(4)) for i in range(4)]

    def exterior(x, y):
        # Eliminate e3 wedge e4 using e3 wedge e4 = -e1 wedge e2.
        a, b, c, d, e, f = [(x[i]*y[j]-x[j]*y[i]) % 3
                             for i, j in combinations(range(4), 2)]
        return ((a-f) % 3, b, c, d, e)

    assert all((x+y) % 3 == 0 for x,y in zip(exterior(e1,e2), exterior(e3,e4)))
    brackets = {exterior(x,e1) for x in vectors}
    assert len(brackets) == 27
    assert exterior(e2,e3) not in brackets
    # For every possible central shift of e1, some central coordinate
    # yields an image not conjugate to the inverse.
    for shift in product(range(3), repeat=5):
        assert any(tuple((x+2*y) % 3 for x,y in zip(shift,z)) not in brackets
                   for z in [(0,)*5, exterior(e2,e3)])
    print("Genus-two exterior-square and conjugacy checks passed.")


def field_checks():
    """Work in the power basis of F_5[X] modulo X^6 + X + 2."""
    def add(*args):
        return tuple(sum(t) % 5 for t in zip(*args))


    def scale(k, x):
        return tuple(k*i % 5 for i in x)


    def sub(x, y):
        return add(x, scale(-1,y))


    def mul(x, y):
        z = [0]*11
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                z[i+j] += a*b
        for i in range(10,5,-1):
            z[i-6] -= 2*z[i]
            z[i-5] -= z[i]
        return tuple(a % 5 for a in z[:6])


    basis = [tuple(int(i == j) for j in range(6)) for i in range(6)]
    one, X = basis[:2]
    zero = scale(0,one)


    def power(x, k):
        out = one
        while k:
            if k % 2:
                out = mul(out,x)
            k //= 2
            x = mul(x,x)
        return out


    def rank(a):
        a = [list(row) for row in a]
        k = 0
        for j in range(len(a[0])):
            i = next((i for i in range(k,len(a)) if a[i][j]),None)
            if i is None:
                continue
            a[i],a[k] = a[k],a[i]
            for i in range(k+1,len(a)):
                a[i] = [(x*a[k][j]-y*a[i][j])%5 for x,y in zip(a[i],a[k])]
            k += 1
        return k


    def tr(x):
        v = add(*(power(x,5**k) for k in range(6)))
        assert v == scale(v[0],one)
        return v[0]


    def bracket(x,y):
        return sub(mul(x,power(y,5)),mul(y,power(x,5)))


    def pair(x,w):
        return tr(mul(x,w))

    # Frobenius criterion for degree 6. Full rank means a unit in the quotient.
    assert power(X,5**6) == X
    for i in (2,3):
        assert rank([mul(x,sub(power(X,5**i),X)) for x in basis]) == 6
    assert rank([bracket(x,y) for x in basis for y in basis]) == 6
    assert rank([[pair(x,w) for w in basis] for x in basis]) == 6
    u = (4,3,0,2,3,0)
    e = [power(u,5**k) for k in range(3)]
    assert power(u,125) == u and add(*(mul(e[i],e[(i+1)%3]) for i in range(3))) == zero
    alpha = power(X,651)
    assert power(alpha,25) == alpha and power(alpha,5) != alpha
    f = [mul(x,alpha) for x in e]
    assert rank(e+f) == 6
    w = [bracket(x,y) for x,y in zip(e,f)]
    assert add(*w) == zero and zero not in w
    # log commutator (x,0,0),(y,0,0) has central coordinate Tr((x+y)B(x,y))/2.
    defect = 3*sum(pair(add(x,y),v) for x,y,v in zip(e,f,w)) % 5
    # Change grade 2 of first b-generator, adding Tr(e0 * adjustment) to the defect.
    adjustment = scale(-defect,power(e[0],5**6-2))
    assert (defect+pair(e[0],adjustment))%5 == 0
    print('alpha',alpha,'a',e,'b',f,'B',w)
    print('central defect',defect,'adjustment',adjustment)
    print('triple brackets', [pair(x,w[0]) for x in e+f])
    assert pair(f[0],w[0]) == 3
    assert power(X,25) == (0,1,2,4,3,1)
    assert power(X,125) == (0,1,3,4,2,1)
    assert defect == 2 and adjustment == (0,0,2,4,0,4)
    def digits(rows):
        return [''.join(map(str,row)) for row in rows]
    assert digits(e) == ['430230','401202','424123']
    assert digits(f) == ['343240','301324','344033']
    assert digits(w) == ['044102','031332','030121']
    print('Finite field checks passed.')


def matmul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def diag(*x):
    return [[v if i == j else F(0) for i,v in enumerate(x)] for j in range(len(x))]


def tr(a):
    return sum(a[j][j] for j in range(len(a)))


def inverse2(a):
    (x,y),(z,w) = a
    assert x*w-y*z == 1
    return [[w,-y],[-z,x]]


def sym2(x):
    (a,b),(c,d) = x
    return [[a*a,2*a*b,b*b],[a*c,a*d+b*c,b*d],[c*c,2*c*d,d*d]]


def geometric_checks():
    # The identities are polynomial in the side matrices. These exact SL2
    # examples are not assumed to be holonomies of hyperbolic surfaces.
    xs = [[[F(j+1), F(j)], [F(1), F(1)]] for j in range(1,7)]
    for x in xs:
        for y in xs:
            assert sym2(matmul(x,y)) == matmul(sym2(x),sym2(y))
        h = [F(1),F(-1,2),F(1)]
        for i,j in product(range(3),repeat=2):
            assert sym2(inverse2(x))[i][j] == h[i]*sym2(x)[2-j][2-i]/h[j]
    z,u = F(5,3),F(13,11)
    def twist(x,r):
        return matmul(matmul(diag(u**r,u**(-r)),x),diag(u**(-r),u**r))
    for n in (4,6):
        exps = [(-1)**j*(j+1) for j in range(n)]
        r = [j%2 for j in range(n)]
        mat = diag(1,1)
        for x,N,t in zip(xs,exps,r):
            mat = matmul(matmul(mat,diag(z**N,z**(-N))),twist(x,t))
        expanded = F(0)
        for eps in product((1,-1),repeat=n):
            a = z**sum(e*m for e,m in zip(eps,exps))
            a *= u**sum(e*(r[i]-r[i-1]) for i,e in enumerate(eps))
            expanded += a*prod(xs[i][int(e<0)][int(eps[(i+1)%n]<0)]
                               for i,e in enumerate(eps))
        assert tr(mat) == expanded
    for n in (4,5):
        ns = [2,-3,4,1,-5][:n]
        r = [(j+1)%2 for j in range(n+1)]
        mat = twist(xs[0],r[0])
        for x,N,t in zip(xs[1:],ns,r[1:]):
            mat = matmul(matmul(mat,diag(z**N,z**(-N))),twist(x,t))
        expanded = F(0)
        extreme = []
        matrices = [sym2(x) for x in xs[:n+1]]
        for e0 in product((-1,0,1),repeat=n):
            e = (0,)+e0+(0,)
            a = z**(2*sum(x*m for x,m in zip(e0,ns)))
            tp = 2*sum(e[i]*(r[i]-r[i-1]) for i in range(1,n+1))
            a *= prod(m[1-e[i]][1-e[i+1]] for i,m in enumerate(matrices))
            expanded += a*u**tp
            if abs(tp) == 2*n:
                extreme.append(a)
        assert sym2(mat)[1][1] == expanded
        assert len(extreme) == 2
        assert prod(extreme) == 4*prod(prod(sum(x,[])) for x in [xs[0],xs[n]])*prod(
            (x[0][1]*x[1][0])**2 for x in xs[1:n])
    # Exact separation of all possible first differences, including wraparound tests.
    for alphabet in ((-2,0,2),(-2,-1,0,1,2)):
        n = 5
        v = [sum(k*5**i for i,k in enumerate(e)) for e in product(alphabet,repeat=n)]
        assert len(set(v)) == len(alphabet)**n
    print("Closed and open traces, reversed orientation, extreme coefficients and digit tests passed.")


def det_elim(a):
    a = [list(map(F,row)) for row in a]
    ans = F(1)
    for i in range(len(a)):
        j = next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None:
            return F(0)
        if i != j:
            ans = -ans
            a[i],a[j] = a[j],a[i]
        pivot = a[i][i]
        ans *= pivot
        for j in range(i+1,len(a)):
            factor = a[j][i]/pivot
            a[j] = [b-factor*c for b,c in zip(a[j],a[i])]
    return ans


def collar_checks():
    # The first degeneration scaled by 2 pi in three genera. Direct matrices of the coset graph.
    for group,op,one,a,b in [
        (list(permutations(range(3))),perm,(0,1,2),(1,0,2),(1,2,0)),
        ([1,2,3,4,-1,-2,-3,-4],quat,1,2,3),
        (list(range(3)),lambda x,y:(x+y)%3,0,1,0)
    ]:
        def cosets(x):
            h, y = [], one
            while y not in h:
                h.append(y)
                y = op(y,x)
            return list(dict.fromkeys(frozenset(op(g,t) for t in h) for g in group))
        left,right = cosets(a),cosets(b)
        n = len(left)+len(right)
        for g in (3,4,9):
            w = 2*g-3
            mass = [len(x) for x in left]+[w*len(x) for x in right]
            q = [[F(0)]*n for _ in range(n)]
            for h in group:
                v = [int(h in x) for x in left]+[-int(h in x) for x in right]
                for i,j in product(range(n),repeat=2):
                    q[i][j] += F(v[i]*v[j],mass[i])
            k = F(1,w)
            roots = {6:[0,1+k,k,1,1],8:[0,1+k,k,1],3:[0,1+k,k,k]}[len(group)]
            assert len(roots) == n
            for z in range(n+1):
                assert det_elim([[(i==j)*z-v for j,v in enumerate(row)]
                                 for i,row in enumerate(q)]) == prod(z-r for r in roots)
            if len(group) != 3:
                assert prod((x-y)**2 for x,y in combinations(
                    sorted(set(roots)),2)) == k**4*(1+k)**2*(1-k)**2
            else:
                assert prod((x-y)**2 for x,y in combinations(
                    sorted(set(roots)),2)) == k**2*(1+k)**2
    print("Separating-collar mass and graph polynomials passed.")


def seam_checks():
    # Change just the second Frobenius coordinate on BOTH halves and
    # recover the exact averaged nonlinear seam law, including its signs.
    for a,b,r,f,g in product([F(2),F(7,4)],[F(5),F(1,3)],[F(3,2),F(7,9)],
                              [F(7),F(-1)],[F(0),F(2)]):
        def act(f,g):
            second = (g+a*f)/(a-b)
            first = f-second
            return first+r*second,-a*first-b*r*second
        fp,gp = act(f,g)
        fm,gm = act(f,-g)
        j0,j1 = -gp-gm,fp-fm
        x = 4*(r-1)/((a-b)*(r+1))
        assert j0 == x*(a*b*(fp+fm)/2-(a+b)*j0/4)
        assert j1 == x*((gp-gm)/2+(a+b)*j1/4)
    # Evaluate rational jump expressions independently of gamma factors.
    for s in [0.73,0.5+0.29j,0.5+1.3j,1.,0.5]:
        for k in [0.25,0.92,3.]:
            v = cmath.exp(-pi*k)
            e = cmath.exp(1j*pi*s)
            for d in (0,1):
                eps = (-1)**d
                upper = cmath.sin(pi*(s+d-1j*k)/2)/cmath.sin(pi*(1-s+d-1j*k)/2)
                upper *= cmath.exp(-1j*pi*(s-0.5))
                lower = cmath.sin(pi*(s+d+1j*k)/2)/cmath.sin(pi*(1-s+d+1j*k)/2)
                lower *= cmath.exp(1j*pi*(s-0.5))
                assert abs(upper-(1-eps*v/e)/(1+eps*v*e)) < 1e-10
                assert abs(upper/lower-(1-v**2/e**2)/(1-v**2*e**2)) < 1e-10
    # Logarithm generators obtained by differentiating a rational series.
    for c in (F(2),F(3,7),F(-5,3)):
        n = 21
        rows = [[F(0)]*n for _ in range(n)]
        for j in range(1,n+1):
            p = [F(1)]+[c**(t//j)-c**(t//j-2) if t%j == 0 else F(0) for t in range(1,n+1)]
            log = [F(0)]
            for t in range(1,n+1):
                a = p[t]-sum((i*log[i]*p[t-i] for i in range(1,t)), F(0))/t
                log.append(a)
                rows[t-1][j-1] = a
                assert a == ((c**(t//j)-c**(-t//j))/(t//j) if t%j == 0 else 0)
        assert det_elim(rows) == (c-1/c)**n
    print("Seam source identities, lateral ratios and triangular jump filters passed.")


def radial_checks():
    # Independent numerical diagnostic. No external special function package.
    # Shift gamma arguments before using the first seven Stirling corrections.
    def gamma(z):
        z = complex(z)
        factor = 1
        for _ in range(20):
            factor *= z
            z += 1
        correction = sum(c/z**(2*j+1) for j,c in enumerate(
            [1/12,-1/360,1/1260,-1/1680,1/1188,-691/360360,1/156]))
        return cmath.exp((z-0.5)*cmath.log(z)-z+0.5*math.log(2*pi)+correction)/factor

    def mu(s,k):
        return 2*prod(gamma((s+1+t*1j*k)/2)/gamma((s+t*1j*k)/2)
                      for t in (-1,1))

    def integrate(s,k,steps):
        # Unit length. At y=pi/4 evaluate the Frobenius solution by its
        # convergent series and propagate to the waist by the real ODE.
        a,b,c = (s+1j*k)/2,(s-1j*k)/2,s+0.5
        term,total,deriv = 1.,1.,0.
        for j in range(1,120):
            term *= 0.5*(a+j-1)*(b+j-1)/((c+j-1)*j)
            total += term
            deriv += 2*j*term
        y = pi/4
        u,v = total,s*total+deriv  # common factor cancels
        h = (pi/4)/steps
        def pot(x):
            return k*k-s*(1-s)/sin(x)**2
        for j in range(steps):
            y = pi/4+j*h
            z = pot(y+h/2)
            a1,b1 = v,pot(y)*u
            a2,b2 = v+h*b1/2,z*(u+h*a1/2)
            a3,b3 = v+h*b2/2,z*(u+h*a2/2)
            a4,b4 = v+h*b3,pot(y+h)*(u+h*a3)
            u += h*(a1+2*a2+2*a3+a4)/6
            v += h*(b1+2*b2+2*b3+b4)/6
        return v/u

    err = 0.
    for s,k in product([0.5,0.83,1.,0.5+0.73j,0.5+1.91j,1.5,2.5],
                       [0.19,0.61,1.3,2.7]):
        a,b = mu(s,k),mu(1-s,k)
        expected = (cosh(pi*k)+cmath.cos(pi*s))/(cosh(pi*k)-cmath.cos(pi*s))
        err = max(err,abs(b/a-expected)/(1+abs(expected)))
        err = max(err,abs(integrate(s,k,480)-a)/(1+abs(a)))
    assert err < 2e-9, err
    print("Radial diagnostic passed. Largest scaled error %.3g" % err)


def response_checks():
    # Offsets on a lifted source circle, using full turns of length o.
    for o,n in product(range(1,7),range(1,9)):
        k = 2*pi*n/o
        offsets = [0.11,-0.17,0.27,0.46]
        for r in range(o):
            x,y = offsets[0],offsets[2]
            for a in range(o):
                v = [cos(k*(x+r)),sin(k*(x+r))]
                w = [cos(k*(y+(r+a)%o)),sin(k*(y+(r+a)%o))]
                assert abs(sum(i*j for i,j in zip(v,w))-cos(k*(x-y-a))) < 1e-12
    # Small-eta stationary point and phase checks for R6.
    for d in [0.4,1.,2.2,3.]:
        for eta in [0.001,0.027,0.052]:
            b = asin(eta/math.sinh(d))
            v = asin(eta/math.tanh(d)/sqrt(1+eta**2))
            dist = asinh(math.sinh(d)*cos(v))
            assert abs(cosh(dist)-cosh(d)*cos(b)*cos(v)-sin(b)*sin(v)) < 1e-11
            assert abs(cosh(d)*sin(b)*cos(v)-cos(b)*sin(v)) < 1e-11
            assert abs((cosh(d)*cos(b)*sin(v)-sin(b)*cos(v))/math.sinh(dist)-eta) < 1e-11
    # Exact confluent sampling matrix: four, three and four amplitudes.
    group_sizes = [(F(2),4),(F(3,5),3),(F(-1,3),4)]
    n = sum(m for r,m in group_sizes)
    matrix = [[r**i*i**j for r,m in group_sizes for j in range(m)] for i in range(n)]
    assert det_elim(matrix)
    print("Lift offsets, two-axis saddles and confluent sampling passed.")


if __name__ == "__main__":
    character_checks()
    collar_checks()
    field_checks()
    genus_two_check()
    geometric_checks()
    seam_checks()
    radial_checks()
    response_checks()
    print("PASS. Finite checks only. The all-cover and analytic arguments are in the manuscript.")
