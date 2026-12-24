"""Derive a batch solver from the exact, SHA-256-pinned CUDA source in source/."""
from pathlib import Path
import hashlib,os,re
os.chdir(Path(__file__).resolve().parent)
b=Path('source/vectorAdd.cu').read_bytes()
assert hashlib.sha256(b).hexdigest()=='ebf5eecbe837872e9f4c1d4ab1068f4672f952ff4e31a171c2bbc06d45bd68b2'
s=b.decode('latin1').replace('\r\n','\n')
ini=s[s.index('__global__ void initialConditions'):s.index('__global__ void computeState')]
# Keep all cell update expressions from computeState. The host supplies paired maps.
body=s[s.index('//Index Variables to make life easier'):s.index('if (change_noise == true)')]
body=re.sub(r'^\s*(?:ACH_values|GcaL_values|Pup_values)\[idx\] = .*?;\s*$','',body, flags=re.M)
assert body.count('ion_current[cell_num] = iion;')==1
body=body.replace('ion_current[cell_num] = iion;', 'outI = iion;')
assert body.count('else { x_temp[')==28
body=body.replace('else { x_temp[','else { ++failures; x_temp[')
# The CUDA tissue branch uses a sum of neighbor voltage differences and no stimulus.
assert 'double Cm = 32;' in s[s.index('__global__ void compute_voltage'):s.index('__global__ void update_voltage')]
core=ini+'''
__device__ __forceinline__ void step_cell(double *x, double step, double coupling, int& failures) {
 constexpr int total_cells=1,cell_num=0,idx=0;
 constexpr bool bar_on=false;
 double x_temp[29],outI;
 '''+body+'''
 double newv=x[0]+step*(coupling-outI/Cm);
 if(isfinite(newv)) x[0]=newv; else ++failures;
 #pragma unroll
 for(int k=1;k<29;k++) x[k]=x_temp[k];
}
'''
Path('build/model.cuh').write_bytes(core.encode('latin1'))
print('Verified source. Generated the initial condition kernel and all 29 updates.')
