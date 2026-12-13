"""Certify the discrete near-neighbour cycle, winding and energy split."""
import json,sys
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from audit import Q,I,dot,sub
from itertools import combinations
def winding(points):
    # Count signed crossings of the positive horizontal ray. Endpoints on it
    # are assigned consistently to the nonpositive side.
    w=0
    for u,v in zip(points,points[1:]+points[:1]):
        assert dot(u,v).a>0 and u[1].a==u[1].b
        cross=u[0]*v[1]-u[1]*v[0]
        if u[1].a<=0<v[1].a:
            assert cross.a>0 or cross.b<0
            w+=int(cross.a>0)
        if v[1].a<=0<u[1].a:
            assert cross.a>0 or cross.b<0
            w-=int(cross.b<0)
    return w
def verify(nominal=False):
    sol=json.loads((base/('nominal_submission.json' if nominal else 'submission.json')).read_text(),parse_float=Q)['solutions']['hard_n64_ar15_tilt04']
    x,p=[[[I(a) for a in u] for u in sol[key]] for key in ('positions','dipoles')]
    assert len(x)==len(p)==64
    phi=winding([v[:2] for v in x])
    theta=winding([[dot(v[:2],v[:2]).root()-I('1.5'),v[2]] for v in x])
    assert (phi,theta)==(2,1)
    # Keep only 12 decimal places with outward rounding between pairs.
    scale=10**12
    sums=[[0,0],[0,0]]
    for i,j in combinations(range(64),2):
        v=sub(x[i],x[j]);r2=dot(v,v);r=r2.root()
        edge=j-i in (1,63)
        if edge:assert r.a>Q('0.37820') and r.b<Q('0.38200')
        else:assert r.a>Q('0.75169')
        e=(dot(p[i],p[j])-I(3)*dot(p[i],v)*dot(p[j],v)/r2)/(r2*r)+I('0.05')/(r2*r2*r2)
        z=sums[int(edge)]
        z[0]+=e.a*scale//1;z[1]-=(-e.b*scale)//1
    return dict(edges=64,threshold='0.5',neighbor_range=['0.37820','0.38200'],
        non_neighbor_distance_gt='0.75169',toroidal_winding=phi,meridional_winding=theta,
        edge_energy_numerators=sums[1],other_energy_numerators=sums[0],denominator=scale)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    import sys
    print(json.dumps(verify('--nominal' in sys.argv),indent=2))
