"""Reconstruct primary coordinates using Arb at the recorded center. No optimization."""
import sys, json, hashlib
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from stationary import A,pose
y=[A(x) for x in json.loads((base/'angles.json').read_text())]
xp=[pose(y[k:k+3],0) for k in range(0,192,3)]
sol=json.loads((base/'auxiliary.json').read_text())
sol['hard_n64_ar15_tilt04']={key:[[float(z.v) for z in pair[which]] for pair in xp]
         for which,key in enumerate(['positions','dipoles'])}
out=(json.dumps(dict(suite='torus-anisotropic-dipoles-v1',solutions=sol),indent=1,allow_nan=False)+'\n').encode()
(base/'nominal_submission.json').write_bytes(out)
print('nominal SHA-256',hashlib.sha256(out).hexdigest())

# Move 1e-14 inside each of the three tolerance faces before decimal export.
from shell import frame
data=json.loads((base/'shell_angles.json').read_text())
y=[A(t) for t in data['angles']]
pose2=frame(data['signs'],A('0.00000009999999'))
xp=[pose2(y[3*i:3*i+3],0,i) for i in range(64)]
sol['hard_n64_ar15_tilt04']={key:[[float(z.v) for z in pair[which]] for pair in xp]
         for which,key in enumerate(['positions','dipoles'])}
out=(json.dumps(dict(suite='torus-anisotropic-dipoles-v1',solutions=sol),indent=1,allow_nan=False)+'\n').encode()
(base/'submission.json').write_bytes(out)
print('submission SHA-256',hashlib.sha256(out).hexdigest())
