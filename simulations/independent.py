"""Recalculate one matched example per architecture with adaptive integration."""
import ctypes as ct
from scipy.integrate import solve_ivp
from screen_analysis import *
import math
D=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
lib=ct.CDLL(str(Path('build/generic_check.dll').resolve()))
lib.ml.argtypes=[D,D,D,ct.c_int,D];lib.ml.restype=None
def run(x,c,dur=10000,amp=0,rate=4):
 def f(t,y):
  dy=np.empty(29);aux=np.empty(13)
  lib.ml(np.ascontiguousarray(y),dy,aux,1,c)
  dy[0]+=amp*math.sin(2.*math.pi*rate*t/1000.)/32
  return dy
 res=solve_ivp(f,(0,dur),x,t_eval=np.arange(0,dur+.1,.5),method='LSODA',max_step=1.,rtol=1.e-9,atol=1.e-12)
 assert res.success and np.isfinite(res.y).all() and (res.y[9:13]>0.).all()
 return res.y.T.copy()
def events(y):
 v=y[:,0]
 t=np.where((v[:-1]<=0)&(v[1:]>0))[0]
 t=.5*(t-v[t]/(v[t+1]-v[t]))
 hits=[]
 for z in t:
  if not hits or z-hits[-1]>=100.:hits.append(float(z))
 return hits
def selected(arch):
 tab=list(csv.DictReader(open('results/screen_'+arch+'.csv')))
 def rank(r):
  return (float(np.square(np.log([float(r['gCaL'])/.2784,float(r['Pup'])/12.,float(r['Kr_ratio']),float(r['NCX_ratio'])])).sum()),int(r['key']))
 s='sine_'+arch
 valid=np.flatnonzero(np.load(path(s)/'class.npz')['strict']&(readx(s,'input')[:,0]<-35)&(readx(s,'input')[:,0]>-95))
 ix=np.load(path(s)/'class.npz')['keys'][valid]
 return min((tab[i] for i in ix),key=rank)
def calculate(arch):
 row=selected(arch)
 key=int(row['key'])
 print(arch,key,flush=True)
 x=readx('grid_'+arch,'input')[key]
 pars=readp('grid_'+arch)[key]
 c=np.ascontiguousarray([x[31],x[30],*pars[:9]])
 pre=run(x[:29].copy(),c,15000)
 ctrl=run(pre[-1],c,20000)
 stimulated=run(pre[-1],c,amp=20)
 post=run(stimulated[-1],c)
 stimulated2=stimulated[-1].copy();control2=ctrl[20000].copy()
 for i in [5,9,10]:
  stimulated2[i]=ctrl[20000,i];control2[i]=stimulated[-1,i]
 reset=run(stimulated2,c);transfer=run(control2,c)
 cp=c.copy();cp[0]=0
 block=run(pre[-1],cp,amp=20)
 after=run(block[-1],cp)
 y=dict(pre=pre[10000:],control=ctrl,stim=stimulated,post=post,reset=reset,transfer=transfer,off=block,off_post=after)
 d={k:events(v) for k,v in y.items()}
 res=dict(arch=arch,key=key,adaptive_stim=len(d['stim']),gpu_stim=int(row['stim_AP']),adaptive_post=len(d['post']),gpu_post=int(row['post_AP']),
   adaptive_reset=len(d['reset']),adaptive_transfer=len(d['transfer']),adaptive_off=len(d['off']),adaptive_off_post=len(d['off_post']),control_APs=len(d['control']),pre_APs=len(d['pre']))
 print(res,flush=True)
 np.savez_compressed(f'checks/{arch}_lsoda.npz',**{k:v[:,[0,5,9,10,11,12]] for k,v in y.items()})
 dump(f'checks/{arch}_independent.json',dict(settings=row,counts=res,events=d))
 return res
if __name__=='__main__':write('results/independent_checks.csv',[calculate(k) for k in ['full','minus3','minimal']])
