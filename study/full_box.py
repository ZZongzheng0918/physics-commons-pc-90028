"""Check the entire product of 192 tolerance intervals by two interval evaluations."""
import json
import sys
from pathlib import Path
from flint import arb as B, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from shell import signs_for

ctx.prec = 256
N = 64
delta = B("1e-7")
u = B(0, delta)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def site(y):
    phi, th, beta = y
    c, s = phi.cos(), phi.sin()
    d, e = th.cos(), th.sin()
    n = (d*c, d*s, e)
    # Tangent basis and dipole direction in the tangent plane.
    ep, et = (-s, c, B(0)), (-e*c, -e*s, d)
    tau = tuple(beta.cos()*v + beta.sin()*w for v, w in zip(ep, et))
    a, m, b = 1+u, 1+u, B("0.4")+u
    w = (m*m-b*b).sqrt()
    assert w > B("0.91") and a > 0
    x = tuple(z + a*k for z, k in zip((c*3/2, s*3/2, B(0)), n))
    p = tuple(b*k + w*v for k, v in zip(n, tau))
    z = (B(0),)*3
    return x, p, [(n, z), (z, tuple(m*t/w for t in tau)),
                  (z, tuple(k-b*t/w for k, t in zip(n, tau)))]


def pair(x, p, y, q, directions):
    # Differentiate C/r^3 - 3AB/r^5 + 1/(20 r^6) directly in each site coordinate.
    v = tuple(xx-yy for xx, yy in zip(x, y))
    r = dot(v, v).sqrt()
    assert r > B("0.378")
    A, D, C = dot(p, v), dot(q, v), dot(p, q)
    f = []
    for dx, dp in directions:
        dr = dot(v, dx)/r
        da = dot(dp, v) + dot(p, dx)
        dd, dc = dot(q, dx), dot(dp, q)
        f.append(dc/r**3 - 3*C*dr/r**4 - 3*(da*D+A*dd)/r**5
                 + 15*A*D*dr/r**6 - 3*dr/(10*r**7))
    return f


def check():
    data = json.loads((HERE/"shell_angles.json").read_text())
    signs = data["signs"]
    ang = [B(v) for v in data["angles"]]
    assert len(ang) == 3*N and ang[0] == 0
    assert len(signs) == N and all(len(s) == 3 and set(s) <= {-1, 1} for s in signs)
    ang = [ang[0]] + [v+u for v in ang[1:]]
    sites = [site(ang[k:k+3]) for k in range(0, 3*N, 3)]
    assert sum(p[2]**2 for _, p, _ in sites)/N > B("0.1018")
    margins = [[], [], []]
    for i, (x, p, directions) in enumerate(sites):
        sums = [B(0)]*3
        for j, (y, q, _) in enumerate(sites):
            if i == j:
                continue
            f = pair(x, p, y, q, directions)
            sums = [a+b for a, b in zip(sums, f)]
        for k, g in enumerate(sums):
            margins[k].append((-signs[i][k]*g).lower())
    direct = [min(m) for m in margins]
    # Cross-check the original Cartesian gradient code with every face widened.
    active, cart = signs_for(ang, [[B(0, 1) for _ in range(3)] for _ in range(N)])
    assert active == signs
    print("direct derivative lower endpoints", *(v.str(12) for v in direct))
    print("Cartesian gradient lower endpoints", *(v.str(12) for v in cart))
    for v, w, c in zip(direct, cart, ["0.09", "85", "48"]):
        assert v > B(c) and w > B(c)
    print("PASS 192 simultaneous intervals, 191 free angles, half-width 1e-7")
    print("PASS all separations > 0.378, Qz > 0.1018")
    print("PASS signed inward derivatives > 0.09, 85, 48 (a, m, b)")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    check()
