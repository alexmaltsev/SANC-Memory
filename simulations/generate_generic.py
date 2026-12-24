from pathlib import Path
import hashlib,re
s=Path('source/cellml_rhs.cpp').read_text()
assert hashlib.sha256(Path('source/cellml_rhs.cpp').read_bytes()).hexdigest()=='2e6c3a8f14d0ff514f80ebf9e04a5b3d3fc90c49c056098359bc32acfac35763'
s='#define _USE_MATH_DEFINES\n'+s
s=s.replace('extern "C" void ml','extern "C" __declspec(dllexport) void ml').replace('int clamp){','int clamp,const double *config){')
for k,v in dict(P_up='config[0]',g_CaL='config[1]',g_Kr='0.08113973*config[2]',kNaCa='187.5*config[3]',g_Ks='0.0259*config[4]',
    g_to='.252*config[4]',g_sus='.02*config[4]',i_NaK_max='2.88*config[4]',g_CaT='0.1832*config[5]',g_if='.15*config[6]',g_b_Na='.00486*config[7]',g_b_Ca='.0006*config[8]',g_st='.003*config[9]',V_nsr_part='.0116*config[10]').items():
 s,n=re.subn('const double '+k+'=[^;]+;', 'const double '+k+'='+v+';',s);assert n==1
Path('build/generic_cell.cpp').write_text(s)
