"""Replay in a temporary directory to keep the archived results unchanged."""
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib,shutil,subprocess,sys,os
root=Path(__file__).resolve().parent
def run(folder,*args):
    print('\n###',folder,*args,flush=True)
    subprocess.run(args,cwd=dst/folder,check=True)
def py(folder,*args):
    run(folder,sys.executable,'-B',*args)
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled. Do not use python -O.')
    os.environ.pop('PYTHONOPTIMIZE',None)
    for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
        os.environ[k]='1'
    for line in (root/'SHA256SUMS').read_text().splitlines():
        sha,name=line.split('  ',1)
        if hashlib.sha256((root/name).read_bytes()).hexdigest()!=sha:
            raise ValueError(f'File changed: {name}')
    print('Archive hashes passed',flush=True)
    with TemporaryDirectory() as work:
        dst=Path(work)/'check'
        shutil.copytree(root,dst,ignore=shutil.ignore_patterns('*.so','__pycache__'))
        py('.','verify_boundary.py')
        py('gain','uniform.py')
        py('gain','gain.py')
        py('gain','-m','unittest','-v','test_gain.py')
        py('gram','verify.py')
        py('scale','experiment.py')
        py('scale','-m','unittest','-v','test_scale.py')
        py('bbtiny','replay_boxes.py')
        py('bbtiny','-m','unittest','-v','test_boxes.py')
        py('asymmetric','verify_blocks.py')
        py('asymmetric','signed_path.py')
        py('asymmetric','-m','unittest','-v','test_blocks.py')
        py('networks','verify_network.py')
        py('networks','-m','unittest','-v','test_graphs.py')
        py('pilot','replay.py')
        if '--stdlib' not in sys.argv:
            py('envelope_demo','envelope.py')
            py('envelope_demo','-m','unittest','-v','test_envelope.py')
            for d in ['warm','cold','hybrid']:
                run(d,'make')
                py(d,'replay.py')
                py(d,'stats.py')
            py('warm','coupling.py')
            py('.','figures.py')
    print('All requested checks passed.',flush=True)
