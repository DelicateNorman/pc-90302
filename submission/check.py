"""Finite independent checks, PC-90302. Keep assertions enabled."""
from itertools import combinations, product
from math import factorial, log2, prod, sqrt
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")
rng = np.random.default_rng(302)


def close(a, b):
    np.testing.assert_allclose(a, b, atol=2e-11, rtol=2e-11)


def h(x):
    return -sum(t*log2(t) for t in x if t > 0)


def marginal():
    u, v, w, z = np.eye(4)
    t = (v+w)/sqrt(2)
    op = lambda x: np.outer(x, x.conj())
    rho = op(u)/3 + 2*op(t)/3
    eig = [2/3, 1/3]
    states = [np.array([sqrt(eig[0]), np.exp(2j*np.pi*k/3)*sqrt(eig[1])])
              for k in range(3)]
    sigma = sum(op(np.kron(x, x)) for x in states)/3
    a = 0.75*op(u) + 1.5*op(t)
    close(a @ sigma, rho)
    close(np.trace(sigma), 1)
    e = log2(3)-4/3
    for n in (1, 2, 3):
        y, s = np.ones((1, 1)), np.ones((1, 1))
        for _ in range(n):
            y, s = np.kron(y, rho), np.kron(s, sigma)
        vals, vec = np.linalg.eigh(y)
        p = vals[vals > 1e-12]
        diag = np.diag(vec.conj().T @ s @ vec).real[vals > 1e-12]
        # sigma is scalar on the support of rho, also on tensor powers.
        close(sum(p*np.log2(p/diag)), n*e)
    close(h(eig)-e/2, log2(3)/2)
    print("Marginal REE comparator through 3 copies: %.10f per copy" % e)


def compositions(n, d):
    if d == 1:
        yield (n,)
    else:
        for i in range(n+1):
            for tail in compositions(n-i, d-1):
                yield (i,)+tail


def exact_kl():
    # Exponentiate (4) after multiplying by the common denominator.
    total = eq = 0
    for q, n in [(2, 18), (3, 13), (4, 9), (5, 8)]:
        grid = list(compositions(n, q))
        for r in grid:
            if min(r) == 0:
                continue
            for t in grid:
                a = prod((n-u)**(n-u)*v**u for u, v in zip(t, r))
                b = prod((n-v)**(n-u)*u**u for u, v in zip(t, r))
                assert a <= b
                if q == 2 or t == r:
                    assert a == b
                total += 1
                eq += a == b
    print("Integer entropy comparisons:", total, "including", eq, "equalities")


def subsets():
    # Direct enumeration, without conditioning on the owner of a position.
    tests = 0
    for k in [(1, 1, 1), (0, 3, 1), (2, 1, 2), (2, 2, 2),
              (2, 1, 1, 1), (1, 1, 1, 1, 1), (0, 0, 3)]:
        n = sum(k)
        pools = [list(combinations(range(n), t)) for t in k]
        keep = np.array([ix for ix in product(*(range(len(p)) for p in pools))
                         if len(set().union(*(set(pools[i][j]) for i, j
                                             in enumerate(ix)))) == n])
        m = factorial(n)//prod(factorial(i) for i in k)
        assert len(keep) == m
        for _ in range(12):
            f = [np.exp(rng.normal(size=len(p))) for p in pools]
            lhs = np.mean(np.prod([x[ix] for x, ix in zip(f, keep.T)], axis=0))
            rhs = prod(np.mean(x**2)**0.5 for x in f)
            assert lhs <= rhs+1e-10
            tests += 1
        angles = rng.uniform(0, 2*np.pi, n)
        phase = [np.array([np.exp(1j*sum(angles[list(s)])) for s in p]) for p in pools]
        num = abs(sum(np.prod([x[ix] for x, ix in zip(phase, keep.T)], axis=0)))**2/m
        close(num, m)
    print("Ordered-subset averages:", tests, "plus 7 phase equality checks")


def weighted():
    # A common phase per trial is essential to the extremal example.
    p = np.array([0.50, 0.25, 0.25])
    s = np.sqrt(p).sum()
    q = np.sqrt(p)/s
    n = 3
    # Direct coefficient tensor and an independent computational partition.
    a = np.zeros((2, 2, 2))
    a[1,0,0], a[0,1,0], a[0,0,1] = np.sqrt(p)
    y = np.kron(np.kron(a, a), a)
    close(np.linalg.norm(y), 1.)
    for k in compositions(n, 3):
        idx = [[x for x in range(2**n) if x.bit_count() == w] for w in k]
        mass = np.sum(y[np.ix_(*idx)]**2)
        m = factorial(n)//prod(factorial(i) for i in k)
        close(mass, m*np.prod(p**k))

    def ratio(vs):
        top = abs(np.einsum("abc,a,b,c", y, *vs))**2
        den = 1.
        for u, r in zip(vs, q):
            b = np.array([1-r, r])
            den *= abs(u)**2 @ np.kron(np.kron(b, b), b)
        return top/den
    close(ratio([np.ones(8)]*3), s**6)
    for _ in range(64):
        v = [rng.normal(size=8)+1j*rng.normal(size=8) for _ in range(3)]
        assert ratio(v) < s**6
    close(h(p)/2, 0.75)
    assert 0.75 < log2(s) < h([0.25, 0.75])
    print("Asymmetric example: %.9f < %.9f < %.9f" %
          (h(p)/2, log2(s), h([0.25, 0.75])))


def channel():
    # Full W input; one party branches on a joint filter across two
    # copies. Other parties use conditional unitaries. D=4.
    w = np.zeros((2, 2, 2))
    w[1,0,0] = w[0,1,0] = w[0,0,1] = 1/sqrt(3)
    y = np.kron(w, w).reshape(-1)
    ghz = np.zeros(64)
    ghz[::21] = 0.5
    def unitary():
        return np.linalg.qr(rng.normal(size=(4, 4))+1j*rng.normal(size=(4, 4)))[0]
    for _ in range(24):
        v = unitary()
        d = rng.random(4)
        success = 0
        complete = np.zeros((64, 64), complex)
        for weights in [d, 1-d]:
            locals_ = [unitary() @ np.diag(np.sqrt(weights)) @ v, unitary(), unitary()]
            k = np.kron(np.kron(*locals_[:2]), locals_[2])
            complete += k.conj().T @ k
            success += abs(ghz @ (k @ y))**2
        close(complete, np.eye(64))
        assert success <= 3/4+1e-12
    # One-copy rotation gives 3/4; forcing comparison with 1/D alone fails.
    had = np.array([[1, 1], [1, -1]])/sqrt(2)
    t = (np.kron(np.kron(had, had), had) @ w.reshape(-1))
    f = abs(t[0]-t[-1])**2/2
    close(f, 0.75)
    assert 0.5 < f < sqrt(3)/2
    print("24 complete conditional channels; LU control %.6f" % f)


if __name__ == "__main__":
    marginal()
    exact_kl()
    subsets()
    weighted()
    channel()
