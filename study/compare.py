"""Compare against Krutikov, PC-90028 issue 713. Only the public coordinates are needed."""
import json,sys,hashlib
from pathlib import Path
from itertools import combinations
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from audit import Q,I,dot,sub
def measure(path):
    raw=path.read_bytes()
    sol=json.loads(raw,parse_float=Q)['solutions']['hard_n64_ar15_tilt04']
    x,p=[[[I(a) for a in u] for u in sol[key]] for key in ('positions','dipoles')]
    assert len(x)==len(p)==64
    adj=[[] for _ in range(64)]
    s=10**12
    by_distance=[[0,0],[0,0]]
    for i,j in combinations(range(64),2):
        v=sub(x[i],x[j]);r2=dot(v,v);r=r2.root()
        assert r.b<Q('0.5') or r.a>Q('0.5')
        near=r.b<Q('0.5')
        if near:
            adj[i].append(j);adj[j].append(i)
        e=(dot(p[i],p[j])-I(3)*dot(p[i],v)*dot(p[j],v)/r2)/(r2*r)+I('0.05')/(r2*r2*r2)
        z=by_distance[int(near)]
        z[0]+=e.a*s//1;z[1]-=(-e.b*s)//1
    assert all(len(t)==2 for t in adj)
    unseen=set(range(64));sizes=[]
    while unseen:
        queue=[next(iter(unseen))];a=0
        while queue:
            k=queue.pop()
            if k in unseen:
                unseen.remove(k)
                a+=1;queue.extend(adj[k])
        sizes.append(a)
    return {'input_sha256':hashlib.sha256(raw).hexdigest(),'cycle_sizes':sorted(sizes),
            'near':by_distance[1],'far':by_distance[0],'denominator':s}
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    ref=Path(sys.argv[1])
    blob=ref.read_bytes().replace(b'\r\n',b'\n')
    assert hashlib.sha1(b'blob '+str(len(blob)).encode()+b'\0'+blob).hexdigest()=='f6001eb381fadae47e50e4a15d8d1bea6db67c19'
    reports={'issue_713':measure(ref),'nominal':measure(base/'nominal_submission.json'),'tolerance':measure(base/'submission.json')}
    print(json.dumps(reports,indent=2))
