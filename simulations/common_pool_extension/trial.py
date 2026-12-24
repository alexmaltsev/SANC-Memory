from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np, os,csv,json,ctypes as c,time,sys
w=Path(__file__).resolve().parent
os.chdir(w)
D=w/'results';D.mkdir(exist_ok=True)
solve=c.CDLL(str(w/'solver.dll')).solve
solve.argtypes=[c.c_int,c.c_void_p,c.c_void_p,c.c_void_p,c.c_double,c.c_int,c.c_int,c.c_void_p];solve.restype=c.c_int
def rows(f):
 with open(f,newline='') as h:return list(csv.DictReader(h))
def write(f,rs):
 with open(f,'w',newline='') as h:
  a=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for r in rs for k in r)));a.writeheader();a.writerows(rs)
def settings(arch,kr,ncx,vol=1):
 a=np.array([kr,ncx,1,1,1,1,1,1,vol,0,0,3],float)
 if arch=='minus3':a[5:8]=0
 elif arch=='minimal':a[2:8]=0
 else:assert arch=='full'
 return a
def initial(g,pup):
 return np.array([-65,1,0,.042,.089,.534/(.445+.534),.02,.22,.69,1,1,.000223,.0001,0,1,1,0,1,0,0,1,0,1,0,1,1.1e-6,3.4e-6,.7499955,.25,0,g,pup*.001,0],float)
def run(x,p,sec,spm=100,adj=None,coef=0):
 x=np.ascontiguousarray(x,dtype=float).copy();p=np.ascontiguousarray(p,dtype=float)
 n=x.size//33;ms=int(round(1000*sec));assert p.size==n*12
 if adj is not None:assert adj.shape==(n,4) and adj.dtype==np.int32 and adj.flags.c_contiguous
 y=np.empty((ms+1,n,3))
 err=solve(n,x.ctypes.data,p.ctypes.data,adj.ctypes.data if adj is not None else None,coef,spm,ms,y.ctypes.data)
 if err:raise ValueError((err,spm,sec, x.reshape(-1,33)[0,:2]))
 return x,y if x.ndim==2 else y[:,0]
def events(v):
 a=np.flatnonzero((v[:-1]<=0)&(v[1:]>0));ts=a-v[a]/(v[a+1]-v[a])
 seen=[]
 for t in ts:
  if not seen or t-seen[-1]>=100:seen.append(t)
 return np.array(seen)
def counts(drive,post,hz=3):
 t=events(np.r_[drive[:-1,0],post[:,0]])-10000
 e=t[t<0];s=t[(t>=0)&(t<10000)]
 every=int(len(e)==hz*10 and np.array_equal(np.floor((e+10000)*hz/1000),np.arange(hz*10)))
 return [len(e),every,len(s),int((s>=250).sum()),float(s[-1]) if len(s) else '']
def params(r):return settings(r['arch'],float(r['kr']),float(r['ncx']))
def initial_ref(r,spm):
 x,pre=run(initial(.464,float(r['Pup'])),params(r),35,spm)
 return x,pre[-10001:]
def test(r,mode,spm,base,save=False,hz=3,amp=20):
 x,pre=base;x=x.copy();p=params(r);t=events(pre[:,0])
 rate=1000/np.mean(np.diff(t)) if len(t)>1 else 0
 reg=int(len(t)>=15 and 1.5<=rate<=4.5 and np.std(np.diff(t))/np.mean(np.diff(t))<.1 and pre[:,0].min()<-40)
 if mode==0:x[30]=float(r['gCaL'])
 p[9]=mode;p[11]=hz
 a,l=run(x,p,30,spm)
 c,s=run(a,p,10,spm);_,sh=run(c,p,10,spm)
 m=max(l[-10001:,0].max(),s[:,0].max(),sh[:,0].max())
 result=dict(arch=r['arch'],key=r['key'],kr=r['kr'],ncx=r['ncx'],Pup=r['Pup'],gCaL=x[30],bias=mode,Hz=hz,amp=amp,step=1/spm,rate=rate,regular=reg,pre_AP=len(t),max_control_mV=m,dormant=int(reg and m<0),sham_NSR=c[10],valid=1)
 if not result['dormant']:return result
 q=p.copy();q[10]=amp
 b,d=run(a,q,10,spm)
 _,rec=run(b,p,10,spm)
 result.update(dict(zip(['evoked','every','post','delayed','last_ms'],counts(d,rec,hz))),stim_NSR=b[10],min_drive=d[:,0].min())
 if result['post']>=2 and result['evoked']>0 or save:
  def branch(y,other,slots,preceding):
   z=y.copy();z[slots]=other[slots]
   _,v=run(z,p,10,spm)
   return v,counts(preceding,v,hz)[2]
  n,result['reset_nsr']=branch(b,c,[10],d)
  reset,result['reset_both']=branch(b,c,[5,9,10],d)
  transfer,result['transfer']=branch(c,b,[5,9,10],s)
  o=a.copy();o[31]=0
  ob,od=run(o,q,10,spm);_,orec=run(ob,p,10,spm)
  result['off_evoked'],result['off_every'],result['off_post']=counts(od,orec,hz)[:3]
  if save:
   np.savez_compressed(D/f"{r['arch']}_{r['key']}_{mode}_{hz}_{amp}_{spm}.npz",pre=pre,lower=l,sham=s,sham_post=sh,drive=d,post=rec,reset_nsr=n,reset_both=reset,transfer=transfer,off_drive=od,off_post=orec)
 return result
def cohort():
 data=[r for r in rows('switch_protocol.csv') if r['arm']=='4Hz']
 assert len(data)==129
 return data
def evaluate(r):
 bas=initial_ref(r,100)
 results=[]
 for mode in [0,5,10]:
  try:res=test(r,mode,100,bas,r['key'] in ('2667','3355','3089'))
  except ValueError as ex:res=dict(arch=r['arch'],key=r['key'],bias=mode,valid=0,error=str(ex))
  results.append(res)
 return results
if __name__=='__main__':
 t=time.monotonic();result=[]
 with ThreadPoolExecutor(12) as pool:
  for i,res in enumerate(pool.map(evaluate,cohort())):
   result.extend(res)
   print(i+1,round(time.monotonic()-t,2),res[0]['arch'],res[0]['key'],[(r.get('dormant'),r.get('evoked'),r.get('post'),r.get('reset_nsr')) for r in res],flush=True)
   write(D/'three_hz.csv',result)
