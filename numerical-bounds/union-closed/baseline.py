"""Local replay of the unmodified Shao–Zhou templates and analytic auxiliary checks.
Uses the archive's original reserve for this baseline stage.
Only the compiler invocation changes for Windows. The separate check.py checks the new data.
"""
from core_rates import core,D,SRC,tempfile
import verify,subprocess
if __name__=='__main__':
    if not __debug__:raise ValueError('enable assertions')
    with tempfile.TemporaryDirectory(dir=D) as tmp:
        folder=D/tmp
        exe=folder/'profiles.exe'
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fsanitize=undefined',
                        '-fsanitize-undefined-trap-on-error',str(SRC/'verify_profile.cpp'),'-o',str(exe)],check=True)
        print('Checking transfer and original moment inequalities.',flush=True)
        verify.tail()
        print('Original tail passed.',flush=True)
        paths=verify.core(folder,verify.RHO)
        verify.pairs(exe,verify.collect(paths,folder))
        print('Original core and all 46 template groups passed.',flush=True)

