"""Audit the actual JSON decimal coordinates for the primary instance. Python >=3.8."""
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations
from pathlib import Path
import json

# Rational endpoints with outward rounding only at square roots and accumulation.
S = 10**30


class I:
    def __init__(self, a, b=None):
        self.a = Q(a)
        self.b = Q(a if b is None else b)
        assert self.a <= self.b

    def __add__(self, other):
        return I(self.a+other.a, self.b+other.b)

    def __sub__(self, other):
        return I(self.a-other.b, self.b-other.a)

    def __mul__(self, other):
        p = [i*j for i in (self.a, self.b) for j in (other.a, other.b)]
        return I(min(p),max(p))

    def __truediv__(self, other):
        assert other.a > 0
        return self*I(1/other.b,1/other.a)

    def root(self):
        assert self.a >= 0
        return I(Q(isqrt(self.a*S*S//1),S),Q(isqrt(self.b*S*S//1)+1,S))

    def error(self, ref):
        return max(abs(self.a-ref),abs(self.b-ref))


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),I(0))


def sub(a,b):
    return [x-y for x,y in zip(a,b)]


def verify(nominal=False):
    raw = json.loads(Path(__file__).with_name('nominal_submission.json' if nominal else 'submission.json').read_text(),
                     parse_float=Q)['solutions']['hard_n64_ar15_tilt04']
    pos,dip = ([[I(v) for v in row] for row in raw[t]] for t in ('positions','dipoles'))
    assert len(pos)==len(dip)==64 and all(len(v)==3 for v in pos+dip)
    err = Q(0)
    for x,p in zip(pos,dip):
        t = dot(x[:2],x[:2]).root()
        h = sub(x,[I('1.5')*x[0]/t,I('1.5')*x[1]/t,I(0)])
        r = dot(h,h).root()
        err = max(err, r.error(1), dot(p,p).root().error(1),
                  (dot(p,h)/r).error(Q('0.4')))
    limit='1e-14' if nominal else '9.9999995e-8'
    assert err < Q(limit)
    qz = sum((p[2]*p[2] for p in dip),I(0))/I(64)
    assert qz.a > Q('0.10187')
    lo,hi = 0,0
    mind = Q(10)
    for i,j in combinations(range(64),2):
        v = sub(pos[i],pos[j])
        d2 = dot(v,v)
        d = d2.root()
        mind = min(mind,d.a)
        h = dot(dip[i],dip[j])-I(3)*dot(dip[i],v)*dot(dip[j],v)/d2
        e = h/(d2*d)+I('0.05')/(d2*d2*d2)
        lo += e.a*S//1
        hi -= (-e.b*S)//1
    assert mind > Q('0.37820')
    assert Q(lo,S) <= Q(hi,S) < Q('-1026.87981430525' if nominal else '-1026.8807100668')
    return dict(energy_lower_numerator=lo,energy_upper_numerator=hi,denominator=S,
                qz_above="0.10187",distance_above="0.37820",constraint_errors_below=limit,
                pair_count=2016)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    import sys
    print(json.dumps(verify('--nominal' in sys.argv),indent=2))
