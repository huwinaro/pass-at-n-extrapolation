"""Offline verification. Run with --full to include extended checks."""
import os, sys, subprocess, time, argparse, shutil
from pathlib import Path
if not __debug__:
    raise RuntimeError("Run without -O")
root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--full",action="store_true")
args=parser.parse_args()
env=dict(os.environ,PYTHONDONTWRITEBYTECODE="1",PYTHON=sys.executable,
         OPENBLAS_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",OMP_NUM_THREADS="1")
env.pop("PYTHONOPTIMIZE",None)
def run(cmd,expected=None,folder="."):
    start=time.time()
    print("Running",folder,cmd,flush=True)
    argv=cmd.split()
    if argv[0].endswith(".py"):
        argv=[sys.executable,"-B"]+argv
    job=subprocess.run(argv,cwd=root/folder,env=env,capture_output=True)
    if job.returncode:
        sys.stderr.buffer.write(job.stdout[-5000:]+job.stderr[-5000:])
        job.check_returncode()
    if expected:
        lines=lambda data:data.decode("utf-8").splitlines()
        ref=lines((root/expected).read_bytes())
        actual=lines(job.stdout)
        if ref!=actual:
            for i,(s,t) in enumerate(zip(actual,ref),1):
                if s!=t:
                    print("First difference, row",i)
                    print("Obtained",s[:160])
                    print("Expected",t[:160]);break
            raise ArithmeticError(("output differs",expected,len(actual),len(ref)))
    last=job.stdout.decode("utf-8").strip().splitlines()
    print("PASS",cmd,"%.2f seconds"%(time.time()-start),flush=True)
    if last:print("   ",last[-1][:122],flush=True)
run("hankel.py","hankel.log")
run("sample_floor.py","finite/sample_floor.log",folder="finite")
run("grid.py","finite/grid.log",folder="finite")
if args.full:
    run("grid_second.py","finite/grid_second.log",folder="finite")
    run("affinity.py","finite/affinity.log",folder="finite")
    import tempfile
    with tempfile.TemporaryDirectory() as workspace:
        base=root/'finite'
        dest=Path(workspace)/'replay'
        for script,ref in [('verify','verify'),('literal','literal'),('report','report')]:
            argv=[sys.executable,'-B',script+'.py','--out',str(dest)]
            if script=='report':argv+=['--dir',str(dest)]
            job=subprocess.run(argv,cwd=base,env=env,capture_output=True)
            if job.returncode:
                sys.stderr.buffer.write(job.stdout[-2400:]+job.stderr[-2400:])
                job.check_returncode()
            if job.stdout.splitlines()!=(base/(ref+'.log')).read_bytes().splitlines():
                raise ArithmeticError(('replay',ref))
            print('PASS',script,flush=True)
        for name in ['bounds','thresholds','curve','digits','hidden','observed']:
            if (dest/(name+'.csv')).read_bytes().splitlines()!=(base/(name+'.csv')).read_bytes().splitlines():
                raise ArithmeticError(('figure data',name))
            print('PASS',name,flush=True)
else:
    run("verify.py 100,10 100,64 1000,16 1000,32 1000,57 1000,58 1000,64",folder="finite")
    run("literal.py 1000,16",folder="finite")
print('PASS all selected checks')
