"""Symmetry-informed multistart for the 64-particle primary instance."""
from pathlib import Path
import sys, os
for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.optimize import minimize
from multiprocessing import Pool
from time import time
import json
from model import objective
tau=2*np.pi

def optimize(y,it=1600):
    return minimize(lambda a:objective(a)[:2],np.asarray(y).ravel(),jac=True,
                    method='L-BFGS-B',options=dict(ftol=3.e-15,gtol=2.e-9,maxiter=it,maxcor=12,maxls=50))

def curve(n,p,t,flip=1):
    # Closed curve sampled nearly uniformly in arc length.
    def xyz(p,t):
        r=1.5+np.cos(t)
        return np.column_stack((r*np.cos(p),r*np.sin(p),np.sin(t)))
    x=xyz(p,t)
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(x,axis=0),axis=1))]
    targets=np.arange(n)*s[-1]/n
    grid=np.arange(len(p))
    u=np.interp(targets,s,grid)
    d=np.interp(u,grid,np.gradient(p))
    t0=np.interp(u,grid,t)
    b=np.arctan2(np.interp(u,grid,np.gradient(t)),(1.5+np.cos(t0))*d)
    return np.column_stack((np.interp(u,grid,p),t0,b+(np.pi if flip<0 else 0)))

def make(i):
    rng=np.random.RandomState(15991+i)
    u=np.linspace(0,tau,1001)
    if i==0:
        return 'pilot',np.load('pilot.npy').reshape(-1,3)
    if i<=240:
        k=i%13+28
        m=64-k
        b=rng.uniform(.4,2.)
        phi=rng.uniform(0,tau)
        v=rng.choice([1,2,3])
        beta=rng.uniform(-1,1)
        t1=np.arccos(np.clip(k*.39/tau-1.5,-.995,.995))+b*np.sin(v*u+phi)
        t2=-np.arccos(np.clip(m*.39/tau-1.5,-.995,.995))+b*np.sin(v*u+phi+beta)
        y=np.vstack([curve(k,u,t1),curve(m,u,t2,rng.choice([-1,1]))])
        name='two-waves'
    elif i<=440:
        # Closed spiral with toroidal and meridional winding numbers.
        p,t=[(1,3),(2,1),(2,3),(1,4),(1,2),(3,1),(1,1),(2,2),(0,1),(2,0)][i%10]
        b=rng.uniform(.05,1.1)
        y=curve(64,p*u+b*np.cos(rng.randint(1,5)*u),t*u+rng.uniform(0,tau)+b*np.cos(rng.randint(1,6)*u+rng.rand()*tau))
        name='winding-%d-%d'%(p,t)
    elif i<=580:
        k=i%4+2
        ns=np.repeat(int(64/k),k)
        ns[:64-sum(ns)]+=1
        waves=[]
        for j,n in enumerate(ns):
            b=rng.uniform(.0,.8)
            p,t=[(1,1),(0,1),(1,0),(1,0)][i%4]
            if k>2 and i%2==1:p,t=1,0
            waves.append(curve(n,u*p+tau*j/k+b*np.cos(u),t*u+(tau*j/k if t==0 else 0)+b*np.sin(u+rng.rand()*tau),rng.choice([1,-1])))
        name='multi';y=np.vstack(waves)
    elif i<=780:
        # Mutations of the pilot, including reflections, relative shifts and polarity changes.
        y=np.load('pilot.npy').reshape(-1,3)
        y[:33,0]+=rng.uniform(-np.pi,np.pi)
        if i%2==0:y[:33,2]+=np.pi
        if i%3==0:y[:33,1:]*=-1
        if i%5==0:
            j=rng.randint(64); y[j,1]+=rng.uniform(.7,2.5)
        name='mutated'
    elif i<=860:
        y=np.column_stack((rng.uniform(0,tau,64),rng.uniform(0,tau,64),rng.uniform(0,tau,64)))
        name='random'
    else:
        # Additional homotopy classes including split windings.
        k=i%6+1
        ns=np.repeat(int(64/k),k)
        ns[:64-sum(ns)]+=1
        waves=[]
        for j,n in enumerate(ns):
            b=rng.uniform(.0,.72)
            p,t=rng.choice([0,1]),rng.choice([-1,1])
            if k==1:p,t=2,1
            waves.append(curve(n,u*p+tau*j/k+b*np.cos(rng.randint(1,4)*u),t*u+b*np.sin(u+rng.rand()*tau),rng.choice([1,-1])))
        name='mixed';y=np.vstack(waves)
    return name,(y+rng.normal(0,rng.uniform(.001,.045),y.shape))

def run(i):
    name,y=make(i)
    opt=optimize(y,1700 if i else 10000)
    E,g,x=objective(opt.x)
    return [i,name,E,np.mean(x[:,1,2]**2),np.linalg.norm(g),opt.nit,opt.x.tolist()]

if __name__=='__main__':
    size=int(sys.argv[1]) if len(sys.argv)>1 else 960
    t=time()
    objective(np.load('pilot.npy'))
    best=0
    with Pool(3) as pool, open('multistart.jsonl','w') as f:
        for row in pool.imap(run,range(size),chunksize=4):
            f.write(json.dumps(row)+'\n')
            if row[2]<best or row[0]%100==0:
                best=min(row[2],best)
                f.flush()
                print(*row[:6],round(time()-t,1),flush=True)
