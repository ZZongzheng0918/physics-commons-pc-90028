"""Interval automatic differentiation and proof of a local minimum on the exact manifold."""
from pathlib import Path
import sys, json, time, math
BASE=Path(__file__).resolve().parent
import numpy as np
from flint import arb as A, arb_mat, ctx
ctx.prec=256

# A scalar second jet for the three angles at each endpoint of one unordered pair.
idx=[(i,j) for i in range(6) for j in range(i+1)]
zero=A(0)
class Jet:
    __slots__='v','d','h'
    def __init__(self,v,d,h):
        self.v,self.d,self.h=v,d,h
    def __add__(self,b):
        if not isinstance(b,Jet): return Jet(self.v+b,self.d,self.h)
        return Jet(self.v+b.v,[a+t for a,t in zip(self.d,b.d)],[a+t for a,t in zip(self.h,b.h)])
    __radd__=__add__
    def __sub__(self,b):
        return Jet(self.v-b.v,[a-t for a,t in zip(self.d,b.d)],[a-t for a,t in zip(self.h,b.h)])
    def __mul__(self,b):
        if not isinstance(b,Jet): return Jet(self.v*b,[x*b for x in self.d],[x*b for x in self.h])
        return Jet(self.v*b.v,[x*b.v+y*self.v for x,y in zip(self.d,b.d)],
          [self.h[k]*b.v+b.h[k]*self.v+self.d[i]*b.d[j]+self.d[j]*b.d[i] for k,(i,j) in enumerate(idx)])
    __rmul__=__mul__
    def compose(self,v,f1,f2):
        return Jet(v,[x*f1 for x in self.d],[self.h[k]*f1+self.d[i]*self.d[j]*f2 for k,(i,j) in enumerate(idx)])
    def inv(self):
        u=1/self.v
        return self.compose(u,-u*u,2*u*u*u)
    def pow_neg_three_halves(self):
        u=1/self.v; v=u*u.sqrt()
        return self.compose(v,-3*v*u/2,15*v*u*u/4)

def trig(x,i):
    c,s=x.cos(),x.sin()
    d=[zero]*6; d[i]=A(1)
    q=Jet(x,d,[zero]*21)
    return q.compose(c,-s,-c),q.compose(s,c,-s)

def pose(row,side):
    c,s=trig(row[0],side)
    a,b=trig(row[1],side+1)
    e,f=trig(row[2],side+2)
    tang=A(21).sqrt()/5
    h=a*A('0.4') - f*b*tang
    w=b*A('0.4') + f*a*tang
    return [(a+1.5)*c,(a+1.5)*s,b],[h*c-e*s*tang,h*s+e*c*tang,w]

def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]

def evaluate(y,frame=None):
    n=64
    def place(j,side):
        if frame is None: return pose(y[j:j+3],side)
        return frame(y[j:j+3],side,j//3)
    left=[place(j,0) for j in range(0,3*n,3)]
    right=[place(j,3) for j in range(0,3*n,3)]
    g=[zero]*192; H=[[zero]*192 for _ in range(192)]
    total=zero; gap=A(100)
    for i,(x,p) in enumerate(left):
        for j in range(i):
            z,q=right[j]
            v=[a-b for a,b in zip(x,z)]
            d2=dot(v,v)
            assert d2.v > A('0.36')**2
            if d2.v.lower()<gap: gap=d2.v.lower()
            f=d2.pow_neg_three_halves()
            u=(dot(p,q)-dot(p,v)*dot(q,v)*d2.inv()*3+f*A('0.05'))*f
            total+=u.v
            inds=[3*i,3*i+1,3*i+2,3*j,3*j+1,3*j+2]
            for a,ii in enumerate(inds):
                g[ii]+=u.d[a]
            for a,(ii,jj) in enumerate(idx):
                k,l=max(inds[ii],inds[jj]),min(inds[ii],inds[jj])
                H[k][l]+=u.h[a]
    for k in range(192):
        for l in range(k): H[l][k]=H[k][l]
    return total,arb_mat([[a] for a in g[1:]]),arb_mat([r[1:] for r in H[1:]]),gap.sqrt(),sum(p[2].v**2 for x,p in left)/64

def gradient_norm(g):
    return sum(g[i,0]**2 for i in range(191)).sqrt() if all(g[i,0]**2>=0 for i in range(191)) else sum(abs(g[i,0]).abs_upper() for i in range(191))

def center():
    y=[A(float(x)) for x in np.load(BASE/'polish.npy')]
    assert y[0]==0
    for k in range(10):
        e,g,H,dist,qz=evaluate(y)
        ev=np.linalg.eigvalsh(np.array(H.tolist(),float))
        gn=gradient_norm(g)
        print('Newton',k,e.str(24),gn.str(8),'min eig',ev[:3],flush=True)
        if gn < A('1e-52'): break
        step=H.solve(g)
        if max(abs(float(v[0])) for v in step.tolist())>.2:raise ValueError('reduce Newton step')
        y=[zero]+[(y[j+1]-step[j,0]).mid() for j in range(191)]
    assert gn < A('1e-48')
    (BASE/'angles.json').write_text(json.dumps([x.str(62,radius=False) for x in y],indent=1)+'\n')

def certify():
    # Preconditioning with any real matrix R is valid if the resulting congruence is positive.
    y=[A(x) for x in json.loads((BASE/'angles.json').read_text())]
    assert len(y)==192 and y[0]==0
    e,g,H,dist,qz=evaluate(y)
    gn=sum(abs(g[i,0]).abs_upper() for i in range(191))
    assert gn < A('1e-43')
    vals,V=np.linalg.eigh(np.array(H.tolist(),dtype=float))
    print('spectrum',vals[:5],vals[-1],flush=True)
    lam=A('1e-12')
    R=arb_mat((V.T / np.sqrt(vals)[:,None]).tolist())
    rho=A('1e-25')
    wide=[zero]+[v+A(0,rho) for v in y[1:]]
    E,_,J,dmin,Q=evaluate(wide)
    for i in range(191): J[i,i]-=lam
    B=R*J*R.transpose()
    margin=min((B[i,i]-sum(abs(B[i,j]).abs_upper() for j in range(191) if j!=i)).lower() for i in range(191))
    print('margin',margin.str(8),'E',E.str(26),flush=True)
    assert margin>A('0.1') and gn<lam*rho/2 and Q>A('0.1')
    out=dict(angle_dimension=191,fixed='phi[0]=0',precision_bits=ctx.prec,ball_radius='1e-25',
        center_gradient_norm_lt='1e-43',hessian_eigenvalue_gt='1e-12',preconditioned_margin_gt='0.1',
        center_energy=e.str(46),box_energy=E.str(32),box_minimum_distance_lower=dmin.str(24),
        box_Qz=Q.str(26),floating_eigenvalues_first_6=vals[:6].tolist(),floating_max_eigenvalue=vals[-1])
    (BASE/'local_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=1))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    if '--refine' in sys.argv: center()
    certify()
