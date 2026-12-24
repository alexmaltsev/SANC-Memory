from pathlib import Path
import csv,ctypes as c,numpy as np,os,time,sys
from concurrent.futures import ThreadPoolExecutor
w=Path(__file__).resolve().parent
os.chdir(w)
solver=c.CDLL(str(w/'solver.dll')).solve
solver.argtypes=[c.c_int,c.c_void_p,c.c_void_p,c.c_void_p,c.c_double,c.c_int,c.c_int,c.c_void_p];solver.restype=c.c_int
spec=dict(np.load('starting.npz'))
assert np.array_equal(spec['key'][:219],spec['key'][219:]) and np.all(spec['p'][:,2:8]==0)
assert not np.any(spec['p'][:,9:11])
assert 'double ks = 0.;' in Path('step.h').read_text()
spm=int(sys.argv[1]) if len(sys.argv)>1 else 100
def work(i):
 x=spec['x'][i].copy();p=spec['p'][i].copy();x[31]=0.
 y=np.zeros((35001,3));error=solver(1,x.ctypes.data,p.ctypes.data,None,0,spm,35000,y.ctypes.data)
 a=dict(key=int(spec['key'][i]),factor=1 if i<219 else 1.2,gCaL=x[30],dt_ms=1/spm,guard=error)
 if error:return a
 assert np.max(abs(y[:,1:]-1))<1.e-9
 v=y[:,0];ix=np.where((v[:-1]<=0)&(v[1:]>0))[0];ts=ix-v[ix]/(v[ix+1]-v[ix]);ticks=[]
 for t in ts:
  if not ticks or t-ticks[-1]>=100:ticks.append(t)
 ticks=np.array(ticks)
 return dict(**a,crossings_minus20=sum((v[5000:-1]<=-20)&(v[5001:]>-20)),crossings_minus10=sum((v[5000:-1]<=-10)&(v[5001:]>-10)),AP_5_35=sum(ticks>=5000),AP_25_35=sum(ticks>=25000),last_ms=max(ticks,default=''),min_mV=v[5000:].min(),max_mV=v[5000:].max())
with ThreadPoolExecutor(12) as pool:
 out=[]
 for a in pool.map(work,list(range(219,438)) if spm>100 else list(range(219,438))+list(range(219))):
  out.append(a)
  if len(out)%30==0 or len(out) in [219,438]:
   print(len(out),sum(r['guard']!=0 for r in out),sum(int(r.get('AP_5_35',0))>0 for r in out),flush=True)
   with open(f'counts_{spm}.csv','w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in out for k in r)));wr.writeheader();wr.writerows(out)
