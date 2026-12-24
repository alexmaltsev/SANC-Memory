"""Generate an adjustable version of the same equations. No source editing."""
import generate
from pathlib import Path
s=generate.core
s=s.replace('void step_cell(double *x, double step, double coupling, int& failures)', 'void step_cell(double *x, double step, double coupling, int& failures, const Parameters& p)')
key='double P_up = x[cell_num + Pup_i];'
assert s.count(key)==1
# Scale parameters before either electrical or calcium updates. The complete model is
# recovered at unit conductance and volume multipliers. Omitted gate states decouple.
s=s.replace(key,'''
        g_Kr*=p.kr;
        kNaCa*=p.ncx;
        g_to*=p.other;
        g_sus*=p.other;
        g_Ks*=p.other;
        i_NaK_max*=p.other;
        g_CaT*=p.cat;
        g_if*=p.gf;
        g_b_Na*=p.bna;
        g_b_Ca*=p.bca;
        g_st*=p.st;
        V_nsr_part*=p.volume;
        '''+key)
s=s.replace('double V_sub,','double V_sub,')
assert 'i_b_Ca = Cm * g_b_Ca' in s and 'iion = i_CaL' in s and 'koSRCa = koCa / kCaSR;' in s
Path('build/cells.cuh').write_bytes(s.encode('latin1'))
