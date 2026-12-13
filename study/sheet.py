"""Additional positive energy from the shared normal tilt. See bound.md."""
from pathlib import Path
import sys, json, math
sys.path.insert(0,str(Path(__file__).resolve().parent))
from lower import A,c,alpha,M,eta,tol,ctx,s,check
ctx.prec=128
N=224
pi=A.pi()
h=A('0.6')
def delta_poly():
    p=[A(2)]+[A(0)]*7
    for i,b in enumerate(c):
        u=b/math.factorial(i)
        if i: p[i-1]-=2*i*(2*i+1)*u
        p[i]+=(8*i+6)*u
        p[i+1]-=4*u
    return p
p=delta_poly()
def estimates():
    # Bounds on a single complex angle. All others stay real.
    assert alpha**2*13<180
    assert 180*(h.cosh()-1)<34 and 25*alpha**2+180*h.sinh()<500
    assert h.cosh()<A('1.2')
    assert max(abs(v) for v in p)<3
    kernel=s*alpha**3*A(34).exp() * (8*3*500**7)
    # Includes area multipliers of both surfaces and the dot products.
    assert kernel*(2*pi)**4*3**2*8 < A('1e44')
    q=(-h*N).exp()
    # Three one-angle quadrature errors and the trigonometric interpolation tail.
    assert 6*A('1e44')*q/(1-q)<A('1e-12')
    # Target interpolation is instead done on a doubled grid (2N samples).
    interp=4*A('1e44')*q/(1-(-h).exp())
    assert interp<A('1e-12')
    # Uniform radial perturbation |dE| for displacements at most tol.
    max_deriv=A(0)
    for i,b in enumerate(p):
        v=(p[i+1]*(i+1) if i+1<len(p) else 0)-b
        a=A(i)+A('0.5')
        max_deriv+=abs(v)*(a**i)*a.sqrt()*(-a).exp()
    err=6*pi*pi*s*alpha**3*(2*alpha)*max_deriv*M*tol
    print('shell penalty',err.str(14),flush=True)
    assert err<A('0.03')
    return err
def grid():
    # y=(rho cos(phi),rho sin(phi),sin(theta)), pair opposite source azimuths.
    half=N//2
    ct=[(2*pi*i/N).cos() for i in range(N)]
    st=[(2*pi*i/N).sin() for i in range(N)]
    src=[]
    for j in range(N):
        r=ct[j]+A('1.5')
        for l in range(half+1):
            m=(1 if l in (0,half) else 2)
            src.append((r*ct[l],r*r*st[l]*st[l],st[j],ct[j]*ct[l]*r*m,st[j]*r*m))
    # Evaluate x=(1.5+cos t,0,sin t), opposite target half follows by reflection.
    scale=s*alpha**3*(2*pi/N)**2
    normal=[];tangent=[]
    for i in range(N+1):
        C=(pi*i/N).cos();S=(pi*i/N).sin()
        X=C+A('1.5')
        ex=ez=A(0)
        for x,y2,z,nx,nz in src:
            dx,dz=X-x,S-z
            u=(dx*dx+y2+dz*dz)*(alpha*alpha)
            if u>100:continue
            H=p[-1]
            for b in reversed(p[:-1]):H=H*u+b
            W=H*(-u).exp()
            ex+=W*nx
            ez+=W*nz
        normal.append((C*ex+S*ez)*scale)
        tangent.append((C*ez-S*ex)*scale)
    # Omission of u>100 contributes <1e-20 per angle, even for the total sheet norm.
    assert s*alpha**3*8*3*100**7*A(-100).exp()*(2*pi)**4*3**2*8<A('1e-20')
    return normal,tangent

def verify():
    bound=check()
    err=estimates()
    normal,tangent=grid()
    # |zeta| <= 0.917 for the meridional momentum component.
    assert M*M-eta*eta<A('0.917')**2
    small=A('1e-11')
    pad=A(0,small)
    # Reflect one grid in the horizontal plane.
    ns=normal+normal[-2:0:-1]
    ts=tangent+[-x for x in tangent[-2:0:-1]]
    assert len(ns)==len(ts)==2*N
    norm=(2*pi)**2*sum((A('1.5')+(pi*i/N).cos())*v for i,v in enumerate(ns))/(2*N)+pad
    print('norm preliminary',norm,'samples',ns[0],ns[N//2],ns[N],flush=True)
    assert norm>0 and norm<1713
    # Exactly one trig interpolant per normal/tangential component.
    # Compute upper bounds on their second derivatives using the Fourier coefficients.
    cs=[(pi*i/N).cos() for i in range(2*N)]
    ss=[(pi*i/N).sin() for i in range(2*N)]
    def d2(values):
        values=[v+pad for v in values]
        curv=A(0)
        for k in range(1,N+1):
            a=sum(v*cs[(i*k)%(2*N)] for i,v in enumerate(values))/N
            b=sum(v*ss[(i*k)%(2*N)] for i,v in enumerate(values))/N
            curv+=(a.abs_upper()+b.abs_upper())*k*k
        return curv
    second_n,second_t=d2(ns),d2(ts)
    dn=second_n*(pi/N)**2/8+3*small
    dt=second_t*(pi/N)**2/8+3*small
    assert min(x.lower() for x in ns)>dn
    dot=min((eta*(x-dn)-A('0.917')*(abs(y)+dt)-err).lower() for x,y in zip(ns,ts))
    print('d2',second_n,second_t,'sheet norm',norm,'dot',dot,flush=True)
    assert dot>A('10.75')
    # Report conservative bounds, independent of the last digits of the quadrature.
    selfterm=-32*M*M*s*alpha**3*(A(2)/3+2*c[0]-2*c[1])
    lower=selfterm+(64*A('10.75'))**2/(2*1713)
    assert lower>A('-1423')
    return dict(base=bound,samples_per_source_angle=N,samples_target=2*N,
              surface_norm_squared=norm.str(18),radial_penalty=err.str(16),
              interpolant_curvature_limits=[second_n.str(15),second_t.str(15)],
              minimum_projection_lower=dot.str(17),rounded_projection_lower='10.75',
              rounded_norm_squared_upper=1713,lower_estimate=lower.str(20),proven_lower_bound=-1423)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    report=json.dumps(verify(),indent=2)
    print(report)
    Path(__file__).with_name('sheet_certificate.json').write_text(report+'\n')
