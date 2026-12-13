"""Auxiliary cases only. Primary solution reconstructed separately from angles.json."""
import numpy as np
from general import potential
from scipy.optimize import minimize
import json
from pathlib import Path
tau=2*np.pi
def fit(t):
    N,R,e=t['N'],t['R'],t['eta']
    shape=2-3*e*e
    d=(.1*1.017343/(shape*1.2020569))**(1./3)
    y=tau*np.arange(N)/N
    rng=np.random.RandomState(3000+N)
    best=0
    for i in range(82):
        if i==0:
            x=np.stack([y*N*d/tau/(R+1),y*0,y*0],1)
        elif i==1:
            x=np.stack([y,np.full(N,np.arccos(np.clip(d*N/tau-R,-1,1))),y*0],1)
        elif i<48:
            t0=rng.uniform(0,tau)
            a=rng.uniform(0,1)
            w=rng.randint(1,4)
            x=np.stack([y,t0+a*np.cos(w*y),np.arctan2(-w*a*np.sin(w*y),R+np.cos(t0+a*np.cos(w*y)))],1)
        else:
            z=rng.uniform(.1,.97)
            b=(1-z*z)**.5
            nt=np.stack([np.cos(y),b*np.sin(y),z*np.sin(y)],1)
            theta=np.arctan2(nt[:,2],nt[:,0])
            phi=tau/2+np.arcsin(np.clip(nt[:,1]/R,-1,1))
            x=np.stack([phi,theta,np.full(N,tau/4)],1)
        if i>0:x=x+rng.uniform(-.01,.01,x.shape)
        opt=minimize(lambda u:potential(u,R,e)[:2],x.ravel(),jac=True,method='L-BFGS-B',options={'ftol':1.e-14,'maxiter':2800})
        E,g,X=potential(opt.x,R,e)
        if E<best:
            best=E
            print(t['id'],i,best,flush=True)
            bestsol={'positions':X[:,0].tolist(),'dipoles':X[:,1].tolist()}
    return bestsol
if __name__=='__main__':
    suite=json.loads((Path('..')/'instances.json').read_text())
    sol={t['id']:fit(t) for t in suite['instances'][:-1]}
    Path('auxiliary.json').write_text(json.dumps(sol,indent=1)+'\n')
