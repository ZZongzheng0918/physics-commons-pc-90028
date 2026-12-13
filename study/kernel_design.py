"""Numerical fitting only. Every selected coefficient is certified separately."""
import sys,math
from pathlib import Path
import numpy as np
from scipy.special import erfc,eval_genlaguerre
from scipy.optimize import linprog

def design(alpha,degree,cone=True):
    d=degree+1
    x=np.linspace(.31,6,1001)
    r=x/alpha
    f=2/np.sqrt(np.pi)*np.exp(-x*x)
    L0=2*(erfc(x)/x**3+f*(1+1/x**2))
    B0=erfc(x)/x**3+f/x**2
    L=np.zeros((len(x),d))
    B=L.copy()
    # P(x^2)=sum c_i x^(2i)/i! * 2/sqrt(pi)
    for i in range(d):
        u=f*x**(2*i)/math.factorial(i)
        L[:,i]=-u*((2*i)*(2*i-1)/x**2-(8*i+2)+4*x**2)
        B[:,i]=u*(2*i/x**2-2)
    C=np.zeros(d)
    C[0]=2
    C[1]=-2
    q=np.r_[np.linspace(.001,10,501),np.linspace(10,50,401),np.geomspace(50,1e4,30)]
    # spectral P >= 0, sample in rescaled form
    sp=np.array([2*q*eval_genlaguerre(i,.5,q) for i in range(d)]).T
    norm=np.maximum(1,np.max(abs(sp),axis=1)/1e3)
    # chord -> normal penalty. Piecewise coarse LP approximation
    pmax=.05*alpha**3/x**6
    U=[-sp/norm[:,None],-L,B,-B]
    V=[1/norm,pmax+L0,pmax-B0,pmax+B0]
    if cone:
        m=np.maximum(0,.39999-.185*r**2)**2
        for b in np.linspace(-.98,.98,24):
            h2=np.minimum(1,r*r)
            a=(1+b)/(1+max(0,2*b/(1-b))*h2)
            loss=a*m
            # use tangent envelope to the convex support function
            z=.000001
            a2=(1+(b+z))/(1+max(0,2*(b+z)/(1-b-z))*h2)
            dr=(a2-a)/z*m
            c=1-loss+b*dr
            U.append(c[:,None]*L-dr[:,None]*B)
            V.append(pmax-c*L0+dr*B0)
    else:
        U.append(L);V.append(pmax-L0)
    sol=linprog(C,np.vstack(U),np.hstack(V),bounds=[(None,None)]*d,method='highs')
    if sol.success:
        energy=-32*(2/3+sol.fun)*(2/np.sqrt(np.pi))*alpha**3
        print(round(alpha,3),degree,round(energy,6),np.round(sol.x,9).tolist(),flush=True)
if __name__=='__main__':
    for degree in [2,4,6,8]:
        for a in [3.3,3.5,3.7,3.9,4.,4.1,4.2,4.3,4.5,4.7,4.9]:
            design(a,degree)
