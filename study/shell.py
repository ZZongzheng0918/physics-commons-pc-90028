"""A separate strict local optimum for the full tolerance-based feasible set."""
import sys,json,hashlib
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from stationary import A,np,ctx,arb_mat,trig,dot,evaluate,zero
ctx.prec=256
eps=A('1e-7')
def frame(signs,eps=eps):
    def pose(y,side,i):
        radius=1+eps*signs[i][0]
        norm=1+eps*signs[i][1]
        tilt=A('0.4')+eps*signs[i][2]
        t=(norm*norm-tilt*tilt).sqrt()
        c,s=trig(y[0],side)
        a,b=trig(y[1],side+1)
        e,f=trig(y[2],side+2)
        rho=a*radius+1.5
        h=a*tilt-f*b*t
        return [rho*c,rho*s,b*radius],[h*c-e*s*t,h*s+e*c*t,b*tilt+f*a*t]
    return pose
def sub(x,y):return [a-b for a,b in zip(x,y)]
def signs_for(y,signs):
    # Chain rule in (tube radius, dipole magnitude, normal projection).
    pose=frame(signs)
    X,P=zip(*[([v.v for v in x],[v.v for v in p]) for x,p in [pose(y[3*i:3*i+3],0,i) for i in range(64)]])
    gradients=[]
    for i,(x,p) in enumerate(zip(X,P)):
        dx=[zero]*3;dp=[zero]*3
        for j,(z,q) in enumerate(zip(X,P)):
            if i==j: continue
            v=sub(x,z);h=1/dot(v,v);u=h*h.sqrt()
            a,b=dot(p,v),dot(q,v)
            g=-3*u*h
            c=dot(p,q)-5*a*b*h+A('0.1')*u
            for k in range(3):
                dx[k]+=g*(c*v[k]+b*p[k]+a*q[k])
                dp[k]+=u*q[k]+g*b*v[k]
        phi,t,beta=y[3*i:3*i+3]
        n=[t.cos()*phi.cos(),t.cos()*phi.sin(),t.sin()]
        norm=1+eps*signs[i][1]
        tilt=A('0.4')+eps*signs[i][2]
        d=dot(dp,sub(p,[tilt*w for w in n]))/(norm*norm-tilt*tilt)
        gradients.append([dot(dx,n),norm*d,dot(dp,n)-tilt*d])
    assert all((v>0 or v<0) for r in gradients for v in r)
    return [[1 if v<0 else -1 for v in r] for r in gradients],[min(abs(r[k]).lower() for r in gradients) for k in range(3)]
def find():
    y=[A(x) for x in json.loads((base/'angles.json').read_text())]
    signs,mins=signs_for(y,[[0]*3 for _ in range(64)])
    print('Initial derivatives',mins,'positive displacements',np.sum(signs,axis=0))
    for outer in range(8):
        for k in range(15):
            e,g,H,_,q=evaluate(y,frame(signs))
            gn=sum(abs(g[i,0]).abs_upper() for i in range(191))
            vals=np.linalg.eigvalsh(np.array(H.tolist(),float))
            print('Newton',outer,k,e.str(23),gn.str(6),vals[0],q.str(10),flush=True)
            if gn<A('1e-50'):break
            d=H.solve(g)
            smax=max(abs(float(v[0])) for v in d.tolist())
            print('max step',smax)
            if smax>.1:raise ValueError('large step')
            y=[zero]+[(y[j+1]-d[j,0]).mid() for j in range(191)]
        assert gn<A('1e-48') and vals[0]>0
        fresh,mins=signs_for(y,signs)
        print('end derivatives',mins,'change',np.sum(np.array(fresh)!=np.array(signs)))
        if fresh==signs:break
        signs=fresh
    else:raise ValueError('active set')
    (base/'shell_angles.json').write_text(json.dumps(dict(signs=signs,angles=[v.str(62,radius=False) for v in y]),indent=1)+'\n')
def verify():
    data=json.loads((base/'shell_angles.json').read_text())
    signs=data['signs']
    assert len(signs)==64 and all(len(r)==3 and all(v in (-1,1) for v in r) for r in signs)
    y=[A(v) for v in data['angles']]
    assert len(y)==192 and y[0]==0
    pose=frame(signs)
    e,g,H,_,_=evaluate(y,pose)
    gn=sum(abs(g[i,0]).abs_upper() for i in range(191))
    vals,V=np.linalg.eigh(np.array(H.tolist(),dtype=float))
    lam=A('1e-12');rho=A('1e-25')
    wide=[zero]+[v+A(0,rho) for v in y[1:]]
    E,_,J,dmin,Q=evaluate(wide,pose)
    for i in range(191):J[i,i]-=lam
    R=arb_mat((V.T/np.sqrt(vals)[:,None]).tolist())
    B=R*J*R.transpose()
    margin=min((B[i,i]-sum(abs(B[i,j]).abs_upper() for j in range(191) if j!=i)).lower() for i in range(191))
    assert margin>A('0.1') and gn<A('1e-43') and gn<lam*rho/2 and Q>A('0.1')
    fresh,mins=signs_for(wide,signs)
    assert fresh==signs and min(mins)>0
    out=dict(precision_bits=ctx.prec,angle_dimension=191,fixed='phi[0]=0',radius='1e-25',
        center_gradient_norm_lt='1e-43',hessian_eigenvalue_gt='1e-12',preconditioned_margin_gt='0.1',
        center_energy=e.str(46),box_energy=E.str(32),minimum_distance_lower=dmin.str(24),
        Qz=Q.str(26),floating_min_eigenvalue=vals[0],
        upper_endpoint_counts=np.sum(np.array(signs)>0,axis=0).tolist(),
        abs_partial_derivative_lower_endpoints=[v.str(14) for v in mins])
    print(json.dumps(out,indent=2))
    (base/'shell_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('assertions required')
    if '--refine' in sys.argv: find()
    verify()
