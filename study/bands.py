"""Universal position exclusions from the nonnegative residual. See bound.md."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from lower import A,tol,pair
params=[('0.020','112.9',338,60),('0.035','108',328,61),
        ('0.045','103.25',318,62),('0.052','99.4',310,63),('0.060','94.64',300,64)]
def interval_proof(h_str,a_str,b,m):
    h,a=A(h_str),A(a_str)
    delta=1+tol-((1-tol)**2-h*h).sqrt()
    D2=4*h*h+delta*delta
    minsum=m*a-b*2*A.pi()*(3+delta)
    assert minsum>397
    stack=[(1,96,4)]
    count=0
    while stack:
        i,j,k=stack.pop()
        l=A(i)/2**k
        r=A(A(i+j)/2**(k+1),A(j-i)/2**(k+1))
        diff=l*l-D2
        v=a-b*diff.sqrt() if diff>0 else a
        # If v <= 0 use nonnegativity, already checked in lower.py.
        if v<=0 or pair(r,v.abs_upper()):
            count+=1
            continue
        if k>42:raise ValueError('violation at '+str(r))
        stack.extend([(2*i,i+j,k+1),(i+j,2*j,k+1)])
    return dict(h=h_str,intercept=a_str,slope=b,excluded_count=m,required_outside=65-m,
                residual_if_violated=minsum.str(16),leaves=count)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    rows=[interval_proof(*v) for v in params]
    text=json.dumps(rows,indent=2)
    Path(__file__).with_name('band_certificate.json').write_text(text+'\n')
    print(text)
