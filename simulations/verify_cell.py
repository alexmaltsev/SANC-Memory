"""Adaptive integration check of the selected four-component single-cell model."""
from cell_batch import *
from scipy.integrate import solve_ivp
import ctypes as ct
from process import write,dump
import math

D=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
lib=ct.CDLL(str(Path('build/minref.dll').resolve()))
lib.ml.argtypes=[D,D,D,ct.c_int]+[ct.c_double]*6;lib.ml.restype=None
cfg=json.loads(Path('reference/example.json').read_text())
key=cfg['key']
initial=np.array(cfg['initial'],dtype='d')
params=np.array(cfg['values'],dtype='d')
assert key==3355 and np.all(params[2:8]==0) and params[8]==1
P0=initial[31];g0=initial[30];kr=.08113973*params[0];nc=187.5*params[1]
print('confirm',key,initial[30:32],kr,nc,flush=True)
def segment(x,dur=10000,amp=0.,p=P0,g=g0,vol=1.,gf=0.,sampling=.5,rtol=1.e-9):
 aux=np.empty(13)
 def f(t,y):
  dy=np.empty(29)
  lib.ml(np.ascontiguousarray(y),dy,aux,1,p,g,kr,nc,vol,gf)
  if amp:dy[0]+=amp*math.sin(2.*math.pi*4*t/1000.)/32.
  return dy
 t=np.arange(0,dur+sampling*.3,sampling)
 r=solve_ivp(f,(0,dur),x,method='LSODA',t_eval=t,max_step=1.,rtol=rtol,atol=rtol*.001)
 assert r.success and np.isfinite(r.y).all() and (r.y[9:13]>0.).all() and abs(r.y[25:29].sum(0)-1).max()<1.e-7
 return r.y.T.copy()
def up(y,sampling=.5):
 v=y[:,0];i=np.where((v[:-1]<=0)&(v[1:]>0))[0]
 ts=(i-v[i]/(v[i+1]-v[i]))*sampling;ev=[]
 for t in ts:
  if not ev or t-ev[-1]>=100.:ev.append(float(t))
 return ev
def replay():
 pre=segment(initial[:29].copy(),15000);b=pre[-1]
 sh=segment(b);s=segment(b,amp=20)
 pre2=segment(sh[-1]);post=segment(s[-1])
 off=segment(b,amp=20,p=0.);offpost=segment(off[-1],p=0.)
 r=s[-1].copy();a=sh[-1].copy();r[[5,9,10]]=sh[-1,[5,9,10]];a[[5,9,10]]=s[-1,[5,9,10]]
 reset=segment(r);transfer=segment(a)
 phases=dict(pre=pre,control=sh,control_post=pre2,sine=s,post=post,pump_off=off,pump_off_post=offpost,reset=reset,transfer=transfer)
 np.savez_compressed('checks/adaptive_single.npz',**{k:z[:,[0,5,9,10,11,12]] for k,z in phases.items()})
 out={k:dict(n=len(up(v)),crossings=up(v),last_Vm_mV=v[-1,0],CaNSR_at_end=v[-1,10]) for k,v in phases.items()}
 labs=cfg['control']
 out['pre5_15']=len(up(pre[10000:]))
 out['primary_agrees']=bool(int(labs['stim_AP'])==out['sine']['n'] and int(labs['post_AP'])==out['post']['n'] and not out['control_post']['n'] and not out['pre5_15'])
 out['key']=key
 print('adaptive',[(k,v['n']) for k,v in out.items() if isinstance(v,dict)],flush=True)
 dump('checks/adaptive_single.json',out)
if __name__=='__main__':replay()
