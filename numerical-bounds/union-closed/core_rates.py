from expose import files,D,SRC
import sys,tempfile,json,time
from fractions import Fraction as Q
for file,b in files():
    if file.read_bytes()!=b:raise ValueError(file)
sys.path.insert(0,str(SRC))
import core
from verify_profile import entropy_floor
from pathlib import Path
import itertools
assert set(core.Archive().raw)=={p for p in core.Archive().raw if p==Path(p).name}
original=core.verify
def report(tmp):
    start=time.monotonic()
    t=core.Archive()
    transfers=core.models()
    _,mix,_=core.plain_section(t,tmp)
    print('plain done',int(time.monotonic()-start),flush=True)
    records=[]
    def track(path,B,s,**kw):
        cfg=core.CFG
        name,stem=path.stem.split('-')
        gamma=core.q(t.strips[name][stem]['gamma'])
        weight=1-cfg['gamma']/gamma
        rates=original(path,B,s,**kw)
        for i,(l,h,z,count) in enumerate(rates):
            mixed=core.smallest(mix,l,min(h,Q('.675'))) if weight else 0
            x=((1-weight)*z+weight*mixed)/h
            records.append([float(x),path.stem,i,*map(str,(l,h,z,mixed,weight,x))])
        print(len(records),name,stem,min(r[0] for r in records),int(time.monotonic()-start),flush=True)
        return rates
    core.verify=track
    for j in range(8):
        _,val,count=core.section(t,j,tmp,mix,transfers)
        print('min',core.LABELS[j],val,float(val),count,flush=True)
        (D/'rates.json').write_text(json.dumps(sorted(records)))
if __name__=='__main__':
    with tempfile.TemporaryDirectory(dir=D) as tmp:report(tmp)

