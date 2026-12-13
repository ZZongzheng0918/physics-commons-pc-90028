"""Candidate screening for PC-90028. Angles enforce the exact torus and cone."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = os.environ['MKL_NUM_THREADS'] = '1'
from pathlib import Path
import numpy as np
import json, time
from scipy.optimize import minimize
from numba import njit

@njit(cache=True)
def potential(y, R, eta):
    n = len(y)//3
    xp = np.empty((n,2,3))
    jac = np.zeros((n,3,2,3))
    for i in range(n):
        p,t,b=y[3*i:3*i+3]
        c,s=np.cos(p),np.sin(p)
        a,d=np.cos(t),np.sin(t)
        u,v=np.sqrt(1-eta**2)*np.cos(b),np.sqrt(1-eta**2)*np.sin(b)
        r=R+a
        h=eta*a-v*d
        w=eta*d+v*a
        xp[i,0,:]=r*c,r*s,d
        xp[i,1,:]=h*c-u*s,h*s+u*c,w
        jac[i,0,0,:]=-r*s,r*c,0.
        jac[i,1,0,:]=-d*c,-d*s,a
        jac[i,0,1,:]=-h*s-u*c,h*c-u*s,0.
        jac[i,1,1,:]=-w*c,-w*s,h
        jac[i,2,1,:]=-u*d*c+v*s,-u*d*s-v*c,u*a
    e=0.
    grad=np.zeros_like(xp)
    for i in range(n):
        for j in range(i):
            r2,A,B,C=0.,0.,0.,0.
            for m in range(3):
                dx=xp[i,0,m]-xp[j,0,m]
                r2+=dx*dx
                A+=dx*xp[i,1,m]
                B+=dx*xp[j,1,m]
                C+=xp[i,1,m]*xp[j,1,m]
            inv=1./r2
            f=inv*np.sqrt(inv)
            e+=f*(C-3.*A*B*inv+.05*f)
            g=-3.*f*inv
            D=C-5.*A*B*inv+.1*f
            for m in range(3):
                dx=xp[i,0,m]-xp[j,0,m]
                q=g*(D*dx+B*xp[i,1,m]+A*xp[j,1,m])
                grad[i,0,m]+=q
                grad[j,0,m]-=q
                grad[i,1,m]+=f*xp[j,1,m]+g*B*dx
                grad[j,1,m]+=f*xp[i,1,m]+g*A*dx
    gy=np.zeros_like(y)
    for i in range(n):
        for col in range(3):
            for k in range(2):
                for m in range(3):
                    gy[3*i+col]+=grad[i,k,m]*jac[i,col,k,m]
    return e,gy,xp

