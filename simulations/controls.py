"""Test the same individual minimal-model states with matched SR replacements and pump blockade."""
from cell_batch import *
from screen_analysis import summarize,stats
from process import write,dump
base='grid_minimal';sine='sine_minimal'
def cohort():
 s=np.load(path(sine)/'class.npz')
 key=s['keys'];grid_data=readcases(sine)
 data=summarize(sine)
 initial=readx(sine,'input')
 nml=key//1000
 phys=(initial[:,0]<-35.)&(initial[:,0]>-95.)&(data['vmin'][:,10:].min(1)<-40)
 classes=[('transient, reference rate, Vm',s['strict']&phys),('transient, Vm',s['central']&phys),
          ('robust, reference rate, Vm',s['strong']&s['parent_ok']&phys),
          ('robust, Vm',s['strong']&phys),('activated, response, Vm',s['main']&phys),('response',s['main'])]
 pool=next(((n,v) for n,v in classes if v.sum()),None)
 if pool is None:raise RuntimeError('No eligible primary setting. Inspect the full screen.')
 name,v=pool
 scales=np.array([[(float(q['gCaL'])/.464)/.6,float(q['Pup'])/12.,float(q['Kr_ratio']),float(q['NCX_ratio'])] for q in grid_data])
 dist=np.square(np.log(scales)).sum(1)
 order=np.lexsort((key,dist))
 chosen=order[v[order]][0]
 print('representative',name,'#',int(key[chosen]),grid_data[chosen],flush=True)
 # Mechanism tests for every main-threshold responder, no secondary selection.
 ix=np.flatnonzero(s['main'])
 return name,chosen,ix
def manipulations():
 name,rep,ix=cohort()
 cl=np.load(path(sine)/'class.npz')
 keys=cl['keys'][ix]
 meta=readcases(sine)
 p=readp(sine)[ix]
 p[:,10]=0
 a=readx(base,25)[keys];b=readx(sine,10)[ix]
 assert np.array_equal(a[:,30:],b[:,30:])
 assert np.all(a[:,29]==0) and np.all(b[:,29]==0)
 for x,nm in [(a,'sham'),(b,'sine')]:
  assert np.max(abs(x[:,25:29].sum(1)-1))<1.e-7
 xlist=[];plist=[];labels=[]
 for z,par,swap_src,var in [(b,'reset_SR',a,[5,9,10]),(a,'transfer_SR',b,[5,9,10]),(b,'reset_nsr',a,[10]),(b,'reset_jsr',a,[5,9])]:
  x=z.copy();x[:,var]=swap_src[:,var]
  xlist.append(x);plist.append(p)
  labels.extend([dict(key=int(k),intervention=par,representative=int(ix[j]==rep)) for j,k in enumerate(keys)])
 launch('min_swap',np.concatenate(xlist),np.concatenate(plist),labels,10)
 # Pup switched off at the instant the sine-wave stimulus starts, with the same pre-stimulus state.
 xx=readx(sine,'input')[ix];pp=readp(sine)[ix]
 xx[:,31]=0.
 launch('min_no_pump',xx,pp,[dict(key=int(k),intervention='uptake_zero_at_start') for k in keys],20,drive=10)
def results():
 name,rep,ix=cohort()
 cl=np.load(path(sine)/'class.npz');ids=cl['keys'][ix]
 reset=summarize('min_swap');off=summarize('min_no_pump')
 count=stats(reset,0,10000)[0].reshape(4,len(ix))
 late=stats(reset,250,10000)[0].reshape(4,len(ix))
 valid=(reset['flags'].reshape(4,len(ix))==0).all(0)&(off['flags']==0)
 driven_off=stats(off,0,10000)[0];post_off=stats(off,10000,20000)[0]
 rows=[]
 for k,i in enumerate(ix):
  rows.append(dict(key=int(ids[k]),representative=int(i==rep),eligible=int(valid[k]),reference_rate=int(cl['parent_ok'][i]),transient=int(cl['central'][i]),robust=int(cl['strong'][i]),strict=int(cl['strict'][i]),
   pre_nsr=cl['ns0'][i],sham_nsr=cl['nsctl'][i],sine_nsr=cl['nsd'][i],during=cl['stim'][i],post=cl['post'][i],delayed=cl['delay'][i],
   reset=count[0,k],transfer=count[1,k],network_reset=count[2,k],junction_reset=count[3,k],delayed_reset=late[0,k],delayed_transfer=late[1,k],pump_off_during=driven_off[k],pump_off_post=post_off[k]))
 write('results/single_controls.csv',rows)
 sets={}
 for label,mask in [('all',valid),('robust',valid&cl['strong'][ix]),('transient',valid&cl['central'][ix]),('rabbit_reference_transient',valid&cl['strict'][ix])]:
  sets[label]=dict(n=int(mask.sum()),nsr_gain=int(np.sum((cl['nsd'][ix]>cl['nsctl'][ix])&mask)),lost_reset=int(np.sum((count[0]<2)&mask)),
     induced_transfer=int(np.sum((count[1]>=2)&mask)),lost_network=int(np.sum((count[2]<2)&mask)),lost_junction=int(np.sum((count[3]<2)&mask)),
     both=int(np.sum((count[0]<2)&(count[1]>=2)&mask)),pump_captured=int(np.sum((driven_off>=1)&mask)),
     pump_abolished_among_captured=int(np.sum((driven_off>=1)&(post_off<2)&mask)))
  if mask.any():sets[label].update(median_post=np.median(cl['post'][ix][mask]),median_reset=np.median(count[0,mask]),median_transfer=np.median(count[1,mask]))
 result=dict(groups=sets,selection=name,example=next(z for z in rows if z['representative']),n_excluded=int((~valid).sum()))
 dump('results/single_controls.json',result);print(result,flush=True)
if __name__=='__main__':
 manipulations()
 results()
