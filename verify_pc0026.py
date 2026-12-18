#!/usr/bin/env python3
"""Offline local checks for static massive tori. Run with python3 -I -B.
These identities and stress tests do not solve the global elliptic problem.
"""
from fractions import Fraction as Q
from itertools import product
from random import Random


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


class Poly(dict):
    """Sparse Laurent polynomials over Q with sorted exponent tuples."""
    def __init__(self, d):
        if isinstance(d, str):
            d = {((d, 1),): Q(1)}
        elif isinstance(d, (int, Q)):
            d = {(): Q(d)}
        super().__init__((k, v) for k, v in d.items() if v)

    def __add__(self, b):
        c = self.copy()
        for k, v in Poly(b).items():
            c[k] = c.get(k, 0) + v
        return Poly(c)

    __radd__ = __add__

    def __mul__(self, b):
        c = {}
        for k, v in self.items():
            for j, t in Poly(b).items():
                e = dict(k)
                for x, n in j:
                    e[x] = e.get(x, 0) + n
                term = tuple(sorted((x, n) for x, n in e.items() if n))
                c[term] = c.get(term, 0) + v*t
        return Poly(c)

    __rmul__ = __mul__

    def __sub__(self, b):
        return self + (-1)*b

    def __rsub__(self, b):
        return b + (-1)*self

    def __pow__(self, n):
        if n < 0:
            check(self in (Poly("r"), Poly("w")), "unsupported inverse")
            return Poly({((next(iter(self))[0][0], n),): Q(1)})
        out = Poly(1)
        for _ in range(n):
            out *= self
        return out

    def derivative(self, rules):
        out = Poly(0)
        for k, c in self.items():
            for x, n in k:
                e = dict(k)
                e[x] -= 1
                m = tuple((v, i) for v, i in e.items() if i)
                out += Poly({m: c*n}) * rules[x]
        return out


def symbolic():
    r, y, p, w, q, f, d, L, V = map(Poly, "rypwqfdLV")
    rules = {"r": 1, "y": p, "p": -2*p*r**-1 - y**4,
             "w": q, "q": (2-V)*w*r**-2 - 2*q*r**-1,
             "f": d, "d": (L-V)*f*r**-2 - 2*d*r**-1}

    def D(a):
        return a.derivative(rules)

    P = r**3*(p**2*Q(1, 2) + y**5*Q(1, 5)) + r**2*y*p*Q(1, 2)
    check(D(P) == r**2*y**5*Q(1, 10), "Pohozaev")
    check(D(2*r**2*y) == 2*r*(2*y + r*p), "disk profile")
    check(D(2*y + r*p) == p - r*y**4, "slope")
    z = y + Q(3, 2)*r*p
    check(not (D(r**2*D(z)) + 4*r**2*y**3*z), "scaling mode")
    check(not (D(r**2*D(p)) + (4*r**2*y**3-2)*p), "translation mode")
    term = r**2*f**2*q*w**-1
    square = r**2*(d-f*q*w**-1)**2
    check(D(r**2*f*d-term) == square+(L-2)*f**2, "mode comparison")
    g, a, u, v, t, s, m, k = map(Poly, "gauvtsmk")
    # g denotes gamma, k represents 4π, a is one component of q.
    tr = -1*g*m + g**2*s
    source = k*(g*m + g**2*s)
    check(2*k*(g*m + Q(1, 2)*tr) == source, "time source")
    spatial = 2*k*(g**2*t - Q(1, 2)*a*tr)
    rh = spatial + 2*g**2*u*v - a*source
    check(rh == 2*g**2*(u*v+k*(t-a*s)), "spatial source")
    check(D(r**2*f*d+term) != square+(L-2)*f**2, "mode sign control")
    check(D(P) != r**2*y**5*Q(1, 5), "Pohozaev control")
    check(rh != 2*g**2*(u*v+k*t), "trace control")
    print("PASS 8 symbolic identities and 3 polynomial negative controls")


def supports():
    # Independently minimize energy subject to limiting angular momentum.
    rng = Random(26)
    occupied = equalities = 0
    for j in range(6000):
        gamma = Q(rng.randrange(1, 1000), 1001)
        N = Q(rng.randrange(1, 1001), 1001)
        a2 = Q(rng.randrange(0, 1001), 167) if j % 10 else Q(0)
        eps = Q(rng.randrange(1, 501), 777)
        A = (((1-gamma)/N)**2-1)/gamma
        if j % 5 == 1 and A > 0:
            # Exact equality and both sides at rational relative distance 10^-35.
            a2 = eps**2/A * (1+Q((j//5) % 3 - 1, 10**35))
        predicted = A*a2 > eps**2
        actual = a2 > 0 and N**2*(1+gamma*eps**2/a2) < (1-gamma)**2
        check(predicted == actual, "energy vs angular momentum")
        equalities += int(A*a2 == eps**2)
        if actual:
            speed2 = (A + eps**2/a2)/2
            check(speed2*a2 > eps**2 and N**2*(1+gamma*speed2) < (1-gamma)**2,
                  "interior velocity witness")
            occupied += 1
        if A*a2 == eps**2:
            check((A*a2 >= eps**2) != actual, "closed threshold control")
    check(100 < occupied < 5900 and equalities > 50, "branch coverage")
    print(f"PASS 6000 fibers ({occupied} open, {equalities} exact boundary controls)")


def inverse(g, I):
    # Gauss-Jordan. The test metrics have nonzero leading principal minors.
    rows = [[g[i, j][0] for j in I] + [Q(i == j) for j in I] for i in I]
    for i in I:
        rows[i] = [v/rows[i][i] for v in rows[i]]
        for j in I:
            if i != j:
                rows[j] = [x-rows[j][i]*y for x, y in zip(rows[j], rows[i])]
    return {(i, j): rows[i][len(I)+j] for i in I for j in I}


def curvature(g, n):
    """From arbitrary coordinate jets, compute connection and Ricci directly."""
    I = range(n)
    a = inverse(g, I)
    d = {(i, j, k): g[i, j][1][k] for i, j, k in product(I, repeat=3)}
    dd = {(i, j, k, m): g[i, j][2][k, m]
          for i, j, k, m in product(I, repeat=4)}
    da = {(i, j, m): -sum(a[i, k]*d[k, l, m]*a[l, j] for k in I for l in I)
          for i, j, m in product(I, repeat=3)}
    G, DG = {}, {}
    for i, j, k in product(I, repeat=3):
        C = [d[l, j, k]+d[l, k, j]-d[j, k, l] for l in I]
        G[i, j, k] = sum(a[i, l]*C[l] for l in I)/2
        for m in I:
            DG[i, j, k, m] = sum(da[i, l, m]*C[l] + a[i, l]*(
                dd[l, j, k, m]+dd[l, k, j, m]-dd[j, k, l, m]) for l in I)/2
    ric = {}
    for i, j in product(I, repeat=2):
        ric[i, j] = sum(DG[k, i, j, k] - DG[k, i, k, j] + sum(
            G[k, k, l]*G[l, i, j] - G[k, j, l]*G[l, i, k] for l in I) for k in I)
    return a, G, ric


def contracted_residual(a, G, n, B):
    # Divergence minus half trace gradient via metric compatibility.
    I = range(n)

    def nabla(k, i, j):
        return B[i, j][1][k] - sum(G[l, k, i]*B[l, j][0] +
                                  G[l, k, j]*B[i, l][0] for l in I)
    return [sum(a[i, k]*(nabla(i, k, j)-nabla(j, i, k)/2) for i in I for k in I)
            for j in I]


def metric_trials():
    S, I = range(3), range(4)   # time has index 3
    rng = Random(2600)

    def sample():
        return Q(rng.randrange(-7, 8), rng.randrange(1, 6))

    def jet(value):
        grad = [sample() for _ in S] + [Q(0)]
        hess = {}
        for i in I:
            for j in range(i+1):
                hess[i, j] = hess[j, i] = sample() if i < 3 else Q(0)
        return value, grad, hess

    controls = 0
    for _ in range(64):
        # A non-diagonal positive metric with arbitrary first and second jets.
        B = [[sample() for j in S] for i in S]
        h = {}
        for i in S:
            for j in range(i+1):
                h[i, j] = h[j, i] = jet(Q(i == j)+sum(B[i][k]*B[j][k] for k in S))
        N, dv, ddv = jet(1+abs(sample()))  # value of exp(v), derivatives of v

        def rescale(z, b):
            # Product rule for exp(b v) z.
            x, y, t = z
            a = N**b
            return (a*x, [a*(y[i]+b*x*dv[i]) for i in I],
                    {(i, j): a*(t[i, j]+b*(y[i]*dv[j]+y[j]*dv[i]+x*ddv[i, j])
                               +b*b*x*dv[i]*dv[j]) for i in I for j in I})

        def const(x):
            return Q(x), [Q(0)]*4, dict.fromkeys(product(I, repeat=2), Q(0))

        g = {(i, j): rescale(h[i, j], -2) for i in S for j in S}
        g[3, 3] = rescale(const(-1), 2)
        for i in S:
            g[i, 3] = g[3, i] = const(0)
        a, G, rh = curvature(h, 3)
        ag, Gg, rg = curvature(g, 4)
        lap = sum(a[i, j]*(ddv[i, j]-sum(G[k, i, j]*dv[k] for k in S))
                  for i in S for j in S)
        check(rg[3, 3] == N**4 * lap, "temporal Ricci")
        for i in S:
            check(rg[i, 3] == rg[3, i] == 0, "mixed Ricci")
            for j in S:
                rhs = rh[i, j] + h[i, j][0]*lap
                check(rg[i, j] == rhs-2*dv[i]*dv[j], "spatial Ricci")
                if dv[i]*dv[j]:
                    check(rg[i, j] != rhs+2*dv[i]*dv[j], "reversed sign")
                    controls += 1
        # Gauge propagation requires the cancellation for every spatial tensor.
        tensor = {}
        for i in I:
            for j in range(i+1):
                tensor[i, j] = tensor[j, i] = jet(sample()) if i < 3 else const(0)
        bg = contracted_residual(ag, Gg, 4, tensor)
        bh = contracted_residual(a, G, 3, tensor)
        check(bg == [N**2*z for z in bh]+[Q(0)], "contracted Bianchi reduction")
    check(controls > 300, "Ricci controls")
    print(f"PASS 64 static metric jets, 1024 Ricci and 256 divergence components, {controls} sign controls")


if __name__ == "__main__":
    symbolic()
    supports()
    metric_trials()
