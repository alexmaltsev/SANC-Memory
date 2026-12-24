from trial import *
from functools import lru_cache
from itertools import product
@lru_cache(None)
def grid(N,full=False):
 assert N%2
 r=N//2
 def ij(i,j):return (i,j) if full else tuple(sorted([abs(i),abs(j)],reverse=True))
 allc=[(i,j) for i in range(-r,r+1) for j in range(-r,r+1)]
 sites=sorted(set(ij(*v) for v in allc))
 val={c:i for i,c in enumerate(sites)}
 def ix(i,j):return val.get(ij(i,j),-1)
 adj=np.array([[ix(i-1,j),ix(i,j-1),ix(i,j+1),ix(i+1,j)] for i,j in sites],dtype=np.int32)
 ref=np.array([ix(*c) for c in allc])
 return np.max(np.abs(sites),axis=1),adj,ref
@lru_cache(None)
def prep(g,pu,kr,ncx,spm,sec=15):
 return run(initial(g,pu),settings('full',kr,ncx),sec,spm)
def history(v,sec=None):
 t=events(v);return t if sec is None else t[t>=sec*1000]
def protocol(args,spm=100,save=False,full=False,duration=4,offset=0,extra=False):
 # Duration in seconds and junctional conductance in nS. Cells within a population share parameters.
 N,F,fg,fp,fk,fn,dg,dp,dk,dn,gap,ach=args
 radii,adj,ref=grid(N,full)
 fc=radii<=F//2
 assert (fc[ref]).sum()==F*F
 center=ref[N*N//2];corner=ref[0]
 y,free=prep(fg,fp,fk,fn,spm)
 z,rest=prep(dg,dp,dk,dn,spm)
 def trial(x,sec,c=gap):return run(x,p,sec,spm,adj,c/32)
 p=np.array([settings('full',fk,fn) if h else settings('full',dk,dn) for h in fc])
 a=np.where(fc[:,None],y,z)
 r=dict(N=N,F=F,fg=fg,fp=fp,fk=fk,fn=fn,dg=dg,dp=dp,dk=dk,dn=dn,gap=gap,ach=ach,dt=1/spm,offset=offset,duration=duration,fc_base=len(history(free[:,0],5)),dc_base=len(history(rest[:,0],5)))
 def char(out,v,start,end,lab):
  t=[events(v[:,i,0]) for i in range(len(fc))]
  tr=[s[(s>=start)&(s<end)]-start for s in t]
  counts=np.array([len(s) for s in tr])
  late=np.array([sum(s>=250) for s in tr])
  out.update({lab+'_fc':counts[center],lab+'_dc':counts[corner],lab+'_min':min(counts),lab+'_max':max(counts),lab+'_late_min':min(late),lab+'_fc_late':late[center],lab+'_dc_late':late[corner],lab+'_last':max([s[-1] for s in tr if len(s)] or [-1])})
  return tr
 saved=dict(fc=fc,ref=ref)
 for tag in ['normal','no_pump']:
  if tag=='no_pump':
   zz,_=prep(dg,0.,dk,dn,spm)
   a=np.where(fc[:,None],y,zz)
  b,pre=trial(a,10+offset)
  start=10000+int(round(offset*1000));n=int(round(1000*duration))
  t=char(r,pre,start-5000,start,tag+'_pre')
  saved[tag+'_pre']=pre
  b[fc,32]=ach
  c,dose=trial(b,duration)
  h=char(r,np.concatenate([pre[:-1],dose]),start,start+n,tag)
  saved[tag]=dose
  if extra:
   c[fc,32]=0
   _,rec=trial(c,4);saved[tag+'_wash']=rec
   char(r,np.concatenate([dose[:-1],rec]),n,n+4000,tag+'_wash')
   if tag=='normal':
    for name in ['restored','disconnected','sham','acute','isolated']:
     init=b.copy()
     if name=='restored':
      for k in [5,9,10]:init[~fc,k]=z[k]
     if name=='sham':init[fc,32]=0
     if name=='acute':init[~fc,31]=0
     if name=='isolated':
      init[fc,:]=y;init[fc,32]=ach
     _,v=trial(init,duration,0 if name in ['isolated','disconnected'] else gap)
     saved[name]=v
     char(r,np.concatenate([pre[:-1],v]),start,start+n,name)
 if save:np.savez_compressed(D/(str(save)+'.npz'),**saved)
 return r
def spec(N,F,gap,ach=10,fg=.464,fp=19.2,fk=1.4,fn=1.4,dg=.27840000000000004,dp=21.6,dk=1.4,dn=1.4):return (N,F,fg,fp,fk,fn,dg,dp,dk,dn,gap,ach)
def screening(ls,prefix,nworkers=8):
 t=time.monotonic();rs=[]
 def attempt(arg):
  try:return protocol(arg)
  except ValueError as e:return dict(case=str(arg),error=str(e))
 with ThreadPoolExecutor(nworkers) as pool:
  for i,r in enumerate(pool.map(attempt,ls)):
   print(i,round(time.monotonic()-t,2),ls[i],[r.get(x+s) for x in ['normal_pre','normal','no_pump_pre','no_pump'] for s in ['_fc','_dc','_min','_max']],flush=True)
   rs.append(r);write(D/(prefix+'.csv'),rs)
if __name__=='__main__':
 screening([spec(N,F,g) for N,F in [(3,1),(5,3),(7,3),(7,5),(9,5),(9,7)] for g in [.072,.25,1.,3.]],'pilot',6)
