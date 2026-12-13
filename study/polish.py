import numpy as np
from explore import optimize, objective
from pathlib import Path
import json
def stream(path):
    for line in Path(path).read_text().splitlines():
        if line.endswith(']'):yield json.loads(line)

def grad(y):
    # Holomorphic extension for a complex-step derivative check.
    p,t,b=y.reshape(-1,3).T
    c,s=np.cos(p),np.sin(p)
    a,d=np.cos(t),np.sin(t)
    u,v=np.sqrt(.84)*np.cos(b),np.sqrt(.84)*np.sin(b)
    r=1.5+a
    h,w=.4*a-v*d,.4*d+v*a
    point=np.stack([r*c,r*s,d],1)
    dip=np.stack([h*c-u*s,h*s+u*c,w],1)
    dx=point[:,None,:]-point[None,:,:]
    z=(dx*dx).sum(2)+np.eye(len(y)//3)
    dot=dip@dip.T
    A=(dx*dip[:,None,:]).sum(2)
    B=-A.T
    f=z**(-1.5)
    np.fill_diagonal(f,0)
    g=-3*f/z
    dv=(g[:,:,None]*((dot-5*A*B/z+.1*f)[:,:,None]*dx+B[:,:,None]*dip[:,None,:]+A[:,:,None]*dip[None,:,:])).sum(1)
    dm=f@dip+((g*B)[:,:,None]*dx).sum(1)
    v1,v2,v3=dv.T
    m1,m2,m3=dm.T
    return np.column_stack([-r*s*v1+r*c*v2+(-h*s-u*c)*m1+(h*c-u*s)*m2,
         -d*c*v1-d*s*v2+a*v3-w*c*m1-w*s*m2+h*m3,
         (-u*d*c+v*s)*m1+(-u*d*s-v*c)*m2+u*a*m3]).ravel()
def hess(y):
    return np.stack([grad(y+1.e-22j*e).imag*1.e22 for e in np.eye(y.size)])
def canonical(y):
    a=y.copy().reshape(-1,3)
    a[:,0]-=a[0,0]
    return ((a+np.pi)%(2*np.pi)-np.pi).ravel()
def inspect(y):
    y=canonical(y)
    for i in range(8):
        E,g,pt=objective(y)
        H=hess(y)
        lam,U=np.linalg.eigh(H[1:,1:])
        print('iteration',i,'E',E,'grad',np.linalg.norm(g),'discrepancy',np.linalg.norm(g-grad(y)),
              'Qz',np.mean(pt[:,1,2]**2),'eigen',lam[:5],lam[-1],flush=True)
        if np.linalg.norm(g)<2.e-9:break
        step=np.linalg.solve(H[1:,1:],grad(y)[1:])
        if np.linalg.norm(step)>.08:break
        y[1:]-=step
    return y
if __name__=='__main__':
    rows=sorted(stream('multistart.jsonl'),key=lambda row:row[2])
    best=0
    with open('polished.jsonl','w') as f:
        for r in rows:
            if r[2]>-1020 and r[0] not in [0,800]:continue
            o=optimize(r[-1],8000)
            e,g,t=objective(o.x)
            row=[r[0],r[1],e,np.mean(t[:,1,2]**2),np.linalg.norm(g),o.nit,o.x.tolist()]
            f.write(json.dumps(row)+'\n')
            if e<best:
                best=e; seed=o.x.copy();print('leader',row[:6],flush=True)
    sol=inspect(seed)
    np.save('polish.npy',sol)
    print('unfixed eig',np.linalg.eigvalsh(hess(sol))[:8])
