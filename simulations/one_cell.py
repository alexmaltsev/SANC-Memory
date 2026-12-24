"""Fast Figure 10 replay. Needs Python 3.9+ and a C++17 compiler, with no third-party Python modules."""
from pathlib import Path
import hashlib,json,os,csv,math,subprocess,shutil,sys
base=Path(__file__).resolve().parent;os.chdir(base)
Path('build').mkdir(exist_ok=True)
import cell_model
spec=json.loads(Path('reference/example.json').read_text(encoding='utf8'))
assert spec['key']==3355
s=Path('build/cells.cuh').read_bytes().decode('latin1')
s=s[s.index('__device__ __forceinline__ void step_cell'):].replace('__device__ __forceinline__','inline')
s=s.replace('#pragma unroll','')
literal=lambda a:','.join(format(x,'.17g') for x in a)
s+='constexpr Cell start_values={'+literal(spec['initial'])+'};\n'
s+='constexpr Parameters settings={'+literal(spec['values'])+'};\n'
Path('build/one_cell.h').write_text(s,encoding='utf8')
if os.name=='nt':
 exe=(base/'build/one_cell.exe')
 os.environ['TEMP']=os.environ['TMP']=str(base/'build')
 if shutil.which('cl'):
  subprocess.run(['cl','/nologo','/std:c++17','/O2','/fp:precise','/EHsc','one_cell.cpp','/Fobuild/one_cell.obj','/Febuild/one_cell.exe'],check=True)
 elif shutil.which('g++'):
  subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off','one_cell.cpp','-o',str(exe)],check=True)
 else:
  subprocess.run(['cmd.exe','/d','/c','build_one.cmd'],check=True)
else:
 exe=(base/'build/one_cell')
 subprocess.run([os.environ.get('CXX','g++'),'-O3','-ffp-contract=off','-std=c++17','one_cell.cpp','-o',str(exe)],check=True)
subprocess.run([str(exe)],check=True)
with open('build/one_cell.csv',newline='') as f:series=list(csv.DictReader(f))
with open('results/example_voltage.csv',newline='') as f:ref=list(csv.DictReader(f))
assert len(series)==len(ref)==30001
observed={}
def events(values):
 times=[]
 for i,(u,v) in enumerate(zip(values,values[1:])):
  if u<=0.<v:
   t=(i-u/(v-u))*.001
   if not times or t-times[-1]>=.1:times.append(t)
 return times
for k in ['control','sine','uptake_off','reset_SR','transfer_SR','reset_nsr','reset_jsr']:
 get=lambda rows:[float(v[k+'_mV']) for v in rows]
 a=events(get(series));b=events(get(ref))
 assert len(a)==len(b),(k,len(a),len(b))
 err=max((abs(u-v)*1e3 for u,v in zip(a,b)),default=0.)
 counts=[sum(10*j<=t<10*(j+1) for t in a) for j in range(3)]
 print(k,'APs before, during, after',counts,'max crossing time difference (ms)',round(err,5))
 assert err<1.
 observed[k]=dict(counts=counts,max_abs_delta_ms=err)
assert observed['sine']['counts']==[0,20,11] and observed['uptake_off']['counts']==[0,20,0]
for j in [10000,20000]:
 print('CaNSR at',j//1000,'s',round(float(series[j]['sine_CaNSR_mM']),6),'mM')
observed['CaNSR_mM']=[float(series[j]['sine_CaNSR_mM']) for j in [10000,20000]]
for x,y in zip(observed['CaNSR_mM'],[.6742133782,1.3663199659]):assert math.isclose(x,y,abs_tol=1e-5)
import gzip
with open('build/one_cell_volume.csv',newline='') as f:calc=list(csv.DictReader(f))
with gzip.open('results/volume_example_vm.csv.gz','rt',newline='') as f:vcmp=list(csv.DictReader(f))
with open('results/volume_example_ca.csv',newline='') as f:ccmp=list(csv.DictReader(f))
assert len(calc)==len(vcmp)==30001 and len(ccmp)==3001
for variant,n_post in [('V0.5',1),('V2',17)]:
 aa=events([float(v[variant+'_mV']) for v in calc])
 bb=events([float(v[variant+'_mV']) for v in vcmp])
 ct=[sum(10*j<=t<10*(j+1) for t in aa) for j in range(3)]
 err=max(abs(a-b)*1000. for a,b in zip(aa,bb))
 cerr=max(abs(float(a[variant+'_mM'])-float(b[variant+'_mM'])) for a,b in zip(calc[::10],ccmp))
 assert ct==[0,20,n_post] and len(aa)==len(bb) and err<1. and cerr<1.e-4,(ct,len(bb),err,cerr)
 observed[variant]=dict(counts=ct,max_abs_delta_ms=err,max_abs_delta_mM=cerr)
 print(variant,'APs before, during, after',ct,'maximum calcium difference (mM)',round(cerr,8))
Path('build/one_cell.json').write_text(json.dumps(observed,indent=2)+'\n')
print('Passed. Time courses and summary are in build/one_cell.csv, build/one_cell_volume.csv and build/one_cell.json.')
