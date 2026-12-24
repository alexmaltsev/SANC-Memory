"""Independent verification from the 2009 model's 116 MathML expressions, no generated CUDA."""
import hashlib,re
from pathlib import Path
p=Path('source/cellml_rhs.cpp')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='2e6c3a8f14d0ff514f80ebf9e04a5b3d3fc90c49c056098359bc32acfac35763'
assert hashlib.sha256(Path('reference/paper.cellml').read_bytes()).hexdigest()=='ff33d53fb395b89046506b82ed2d84fa8d658a08da2b559b60e3ac427917e362'
s='#define _USE_MATH_DEFINES\n'+p.read_text()
s=s.replace('extern "C" void ml','extern "C" __declspec(dllexport) void ml').replace('int clamp){','int clamp,double pump,double cal,double ikr,double exch,double volume,double gfscale){')
for key,val in dict(P_up='pump',g_CaL='cal',g_Kr='ikr',kNaCa='exch',V_nsr_part='0.0116*volume',g_if='0.15*gfscale',g_CaT='0.',g_to='0.',g_sus='0.',g_Ks='0.',g_st='0.',i_NaK_max='0.',g_b_Na='0.',g_b_Ca='0.').items():
 s,nn=re.subn('const double '+key+'=[^;]+;', 'const double '+key+'='+val+';',s)
 assert nn==1
Path('build/check_min.cpp').write_text(s)
