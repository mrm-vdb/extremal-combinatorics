"""Pin public data, then unpack a whitelist of the Shao–Zhou core comparison."""
from pathlib import Path
import zipfile,hashlib,io,ast
D=Path(__file__).resolve().parent
SRC=D/'upstream'
names=('core cm_check dm_check future_check interval_entropy verify_mask verify_swap_planes verify_profile '
       'sharp verify verify_angle verify_causal verify_density verify_duo verify_joint verify_low verify_proxy verify_spline verify_trade').split()
def files():
    raw=(D/'certificate.zip').read_bytes()
    if hashlib.sha256(raw).hexdigest()!='d63b7a6ecab39c20d0a2e7b691bac3b1b0ffc04c6edf47bb51590fe44dc2116c':raise ValueError('zip pin')
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        for i in z.namelist():
            file=Path(i)
            if len(file.parts)>3 or file.name in ('','.','..'):continue
            if len(file.parts)==3 and file.parent.name=='data':yield SRC/'data'/file.name,z.read(i)
            if len(file.parts)==2 and (file.name in [n+'.py' for n in names] or file.name=='verify_profile.cpp'):yield SRC/file.name,z.read(i)
def unpack():
    for path,b in files():
        path.parent.mkdir(parents=True,exist_ok=True)
        if path.suffix=='.py':
            tree=ast.parse(b.decode('utf-8'))
            imports=[m.module if isinstance(m,ast.ImportFrom) else ','.join(v.name for v in m.names) for m in ast.walk(tree) if isinstance(m,(ast.Import,ast.ImportFrom))]
            print(path.name,imports)
            for i,l in enumerate(b.decode().splitlines()):
                if any(k in l for k in ('open(','exec(','eval(','system(','__import__','write','unlink','remove(','popen','spawn')):print(i,l[:115])
        if path.exists() and path.read_bytes()!=b:raise ValueError(path)
        path.write_bytes(b)
if __name__=='__main__':unpack()

