"""Continuum lower bound with a positive Fourier multiplier and torus geometry.
The verifier is independent of the search, candidate and the proposer's codes.
"""
from pathlib import Path
import sys, math, json
from fractions import Fraction as F
from flint import arb as A, ctx
ctx.prec=128
coeff=[117274738,25607422,-8759523,-13917535,4881617,-7557980,10441456]
c=[A(k)/10**9 for k in coeff]
alpha=A('3.705')
M=A('1.0000001')
eta=A('0.3999999')
tol=A('1e-7')
def spectral():
    # Q(y) = 1 + 2y sum c_i L_i^{1/2}(y), power coefficients
    m=len(coeff)
    q=[F(1)]+[F(0)]*m
    for i,b in enumerate(coeff):
        for j in range(i+1):
            v=F(1)
            for k in range(i-j):
                v*=F(2*i+1-2*k,2*(k+1))
            q[j+1]+=F(2*b*(-1)**j,10**9*math.factorial(j))*v
    # Homogenize on y=t/(1-t), then recursive Bernstein subdivision
    stack=[(0,[q[j]/math.comb(m,j) for j in range(m+1)])]
    leaves=0
    while stack:
        depth,b=stack.pop()
        if min(b)>0:
            leaves+=1
            continue
        if depth>60: raise ValueError('spectral test failed')
        l,r=[],[]
        while b:
            l.append(b[0]);r.append(b[-1])
            b=[(x+y)/2 for x,y in zip(b,b[1:])]
        stack.extend([(depth+1,l),(depth+1,r[::-1])])
    return leaves

# Polynomials in z=x^2 for x^6 L and x^6 B, after removing the erfc terms.
f=[A(0)]*(len(c)+4)
g=f.copy()
f[2]+=2; f[3]+=2
g[2]+=1
for i,coef in enumerate(c):
    k=coef/math.factorial(i)
    f[i+2]+=-(2*i)*(2*i-1)*k
    f[i+3]+=(8*i+2)*k
    f[i+4]-=4*k
    g[i+2]+=2*i*k
    g[i+3]-=2*k
def horner(p,t):
    res=p[-1]
    for a in reversed(p[:-1]):res=res*t+a
    return res
s=2/A.pi().sqrt()
def pair(r,extra=0):
    x=alpha*r
    u=x*x
    h=x*u*x.erfc()
    e=s*(-u).exp()
    L=2*h+e*horner(f,u)
    B=h+e*horner(g,u)
    budget=alpha**3*(A(1)/20-extra*r**6)
    if abs(L)*M*M<budget and abs(B)*M*M<budget:return True
    if not (L>abs(B)):return False
    d=r+2*tol
    projection=(A('0.181')*d**3+2*tol)/r
    rem=eta-M*projection
    if not rem>0:return False
    w=1/(L+B)
    if B>0:w+=2*B*d*d/((L-B)*(L+B))
    elif not B<=0:w+=2*abs(B)*d*d/((L-B)*(L+B))
    if not w>0:return False
    return L*M*M-rem*rem/w<budget

def check():
    n=spectral()
    assert A('0.181')>A(5)/(16*A(3).sqrt())
    # sufficient bound on sin(m)/(3/2 + cos(m))^2 by 5/4 via stationary point
    z=(A(41).sqrt()-3)/4
    assert (1-z*z).sqrt()/(A('1.5')-z)**2 < A('1.25')
    # exact dyadic cover [1/16, 6] contains all permitted pair distances
    stack=[(1,96,4)]
    count=0; depth=0
    while stack:
        a,b,k=stack.pop()
        r=A(A(a+b)/2**(k+1),A(b-a)/2**(k+1))
        if pair(r):
            count+=1;depth=max(depth,k)
        else:
            if k>=42: raise ValueError('failed radial box '+str(r))
            stack.extend([(2*a,a+b,k+1),(a+b,2*b,k+1)])
    lower=-32*M*M*s*alpha**3*(A(2)/3+2*c[0]-2*c[1])
    print('lower',lower,flush=True)
    assert lower>A('-1561')
    return dict(precision_bits=ctx.prec,alpha='3.705',coeff_numerators=coeff,coeff_denominator=10**9,
        bernstein_leaves=n,radial_leaves=count,max_depth_index=depth,
        lower_self_term=lower.str(27),proven_lower_bound='-1561')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    report=json.dumps(check(),indent=2)
    print(report)
    Path(__file__).with_name('lower_certificate.json').write_text(report+'\n')
