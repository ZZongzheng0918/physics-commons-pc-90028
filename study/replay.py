"""Run read-only checks plus reproducible certificate generation and record real stdout."""
from pathlib import Path
import subprocess,sys,json,os,hashlib
root=Path(__file__).resolve().parent
official=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else root.parent/'reference'
trace=root.parent/'trace'
trace.mkdir(exist_ok=True)
assert (official/'problem_spec.json').is_file()
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONIOENCODING='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
record=trace/'verification.jsonl'
def call(script,*args,ref=False):
    wd=official if ref else root
    command=[sys.executable,'-I','-B',script,*args]
    run=subprocess.run(command,cwd=wd,env=env,encoding='utf8',capture_output=True)
    def scrub(t):
        return t.replace(str(root),'STUDY').replace(str(official),'REFERENCE').replace(str(root.parent),'REPO').replace(str(Path.home()),'HOME')
    row={'cwd':'reference' if ref else 'study','argv':['python',*[scrub(str(x)) for x in command[1:]]],
         'script_sha256':sha(wd/script),'exit':run.returncode,'stdout':scrub(run.stdout),'stderr':scrub(run.stderr)}
    with record.open('a',encoding='utf8') as f:f.write(json.dumps(row)+'\n')
    print(script,*[scrub(str(t)) for t in args],run.returncode,flush=True)
    if run.returncode:raise RuntimeError(row['stderr'])
    return run.stdout
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    record.write_text('')
    assert sha(root.parent/'submission'/'submission.json')==sha(root/'submission.json')
    before=[sha(root/f) for f in ['submission.json','nominal_submission.json']]
    call('assemble.py')
    assert before==[sha(root/f) for f in ['submission.json','nominal_submission.json']]
    for suffix,flags in [('',[]),('nominal_',['--nominal'])]:
        for script,name in [('audit.py','audit.json'),('cycle.py','cycle_certificate.json')]:
            out=call(script,*flags)
            assert json.loads(out)==json.loads((root/(suffix+name)).read_text())
        sub=(root/(suffix+'submission.json') if suffix else root.parent/'submission'/'submission.json')
        out=call('check.py','instances.json',str(sub),ref=True)
        fresh=json.loads(out)
        original=json.loads((root/(suffix+'checker.json')).read_text())
        assert fresh['all_valid'] and fresh['valid_count']==fresh['total_count']==4
        for iid,item in original['instances'].items():
            current=fresh['instances'][iid]
            assert current['valid'] and abs(item['energy']-current['energy']) < 1e-9
        if not suffix:(root.parent/'check_output.txt').write_text(out,encoding='utf8')
        out=call('grade.py','--instances','instances.json','--submission',str(sub),'--spec','problem_spec.json',
                 '--out',str(trace/(suffix+'grade.json')),ref=True)
        z=json.loads((trace/(suffix+'grade.json')).read_text())
        assert z['all_valid'] and z['primary_target']['target_passed'] and z['primary_target']['U_upper']<-1000
        expected=json.loads((root/(suffix+'grade.json')).read_text())['primary_target']
        for field in ['U_lower','U_upper','relative_gap']:
            assert abs(z['primary_target'][field]-expected[field])<1e-9
        assert z['primary_target']['orientational_invariants']['Q_z'] > .10187
        print('grade repeated',z['primary_target']['U_upper'],flush=True)
    for name in ['stationary','shell','lower','sheet','bands']:
        call(name+'.py')
    print('All checks passed.',flush=True)
