"""Single-cell eligibility, response and SR-state audit. No parameter adaptation in this file."""
from cell_batch import *
from process import dump,write
def summarize(name,force=False):
 work=path(name);cfg=config(name);n=cfg['n'];sec=cfg['seconds'];iv=cfg['record_us']/1000.
 if (work/'metrics.npz').is_file() and not force:
  with np.load(work/'metrics.npz') as read:return dict(read)
 assert invalid(name).size==n
 assert hashlib.sha256((work/'input.bin').read_bytes()).hexdigest()==cfg['sha256_x']
 assert hashlib.sha256((work/'stim.bin').read_bytes()).hexdigest()==cfg['sha256_p']
 flags=invalid(name)
 # Invalid trajectories carry explicit exclusion flags. Report all failures.
 counts=np.zeros((n,sec,3),np.int16)
 last=np.full((n,3),-1.e6)
 ev=[]; prev=readx(name,'input')
 vmin=np.zeros((n,sec));vmax=np.zeros_like(vmin);nmean=np.zeros_like(vmin)
 dt=cfg['step_us']*.001
 steps=int(1000/iv);sp=max(1,int(50./iv))
 assert steps%sp==0 and steps*iv==1000
 vm=eachsec(name); ca=eachsec(name,'ca')
 v1=next(vm);c1=next(ca);end=readx(name,'end')
 isok=flags==0
 assert np.array_equal(v1[0,isok],prev[isok,0].astype('f'))
 assert np.array_equal(c1[0,0,isok],prev[isok,10].astype('f'))
 for j in range(sec):
  v=v1; c=c1
  if j<sec-1:
   v1=next(vm);c1=next(ca)
  else:v1=end[None,:,0].astype('f')
  assert np.isfinite(v[:,isok]).all() and np.isfinite(c[:,:,isok]).all()
  assert (c[:,:,isok]>0).all()
  vmin[:,j]=v.min(0);vmax[:,j]=v.max(0);nmean[:,j]=c[:,0].mean(axis=0,dtype='d')
  for i in range(0,len(v),sp):
   w=v[i:i+sp+1] if i+sp<len(v) else np.vstack((v[i:],v1[0]))
   for k,th in enumerate((0,-10,-20)):
    sr,a=np.where((w[:-1]<=th)&(w[1:]>th))
    if not len(a):continue
    va=w[sr,a].astype('d');vb=w[sr+1,a].astype('d')
    tm=1000*j+(i+sr+(th-va)/(vb-va))*iv
    take=(tm-last[a,k]>=100.)&isok[a]
    a=a[take];tm=tm[take]
    if not len(a):continue
    u,first=np.unique(a,return_index=True);tm=tm[first]
    last[u,k]=tm;counts[u,j,k]+=1
    if k==0:ev.append((u,tm))
  if (j+1)%5==0:
   if (work/f'snapshot{j+1}.bin').exists():
    y=readx(name,j+1)
    assert np.array_equal(v1[0,isok],y[isok,0].astype('f'))
    assert np.allclose(y[isok,25:29].sum(1),1.,atol=1e-7,rtol=0)
   print(name,'checked through',j+1,flush=True)
 if len(ev):
  ids=np.concatenate([v[0] for v in ev]);tm=np.concatenate([v[1] for v in ev])
  order=np.lexsort((tm,ids));ids=ids[order];tm=tm[order]
 else:ids=np.array([],int);tm=np.array([])
 assert np.array_equal(np.bincount(ids,minlength=n),counts[:,:,0].sum(1))
 res=dict(ids=ids,tm=tm,flags=flags,vmin=vmin,vmax=vmax,nmean=nmean,counts=counts)
 np.savez_compressed(work/'metrics.npz',**res)
 return res
def stats(m,start,stop):
 n=len(m['flags'])
 keep=(m['tm']>=start)&(m['tm']<stop); ids=m['ids'][keep];t=m['tm'][keep]
 counts=np.bincount(ids,minlength=n)
 shared=ids[1:]==ids[:-1];cl=np.diff(t)[shared];key=ids[1:][shared]
 mcl=np.bincount(key,weights=cl,minlength=n)/np.maximum(counts-1,1)
 var=np.bincount(key,weights=cl**2,minlength=n)/np.maximum(counts-1,1)-mcl**2
 take=counts>1
 fr=np.zeros(n);fr[take]=1.e3/mcl[take];fr[counts==1]=1.e3/(stop-start)
 cv=np.full(n,np.nan);cv[take]=np.sqrt(np.maximum(0.,var[take]))/mcl[take]
 first=np.full(n,np.nan);last=first.copy()
 if len(ids):
  unique,begin=np.unique(ids,return_index=True)
  first[unique]=t[begin]-start;last[unique]=t[begin+counts[unique]-1]-start
 return counts,fr,cv,first,last
def screen_report(arch,force=False):
 name='grid_'+arch; sin='sine_'+arch
 a=summarize(name,force)
 ex=np.load(path(name)/'selection.npz')
 n=len(a['flags']);valid=ex['valid'];silent=ex['silent']
 assert np.array_equal(valid,a['flags']==0)
 assert np.array_equal(silent,valid&(a['vmax'][:,5:].max(1)<0.))
 mm=a['counts'][:,:,0]; pre=mm[:,5:15].sum(1)
 ids=np.where(silent)[0]
 assert not np.any(mm[silent,5:])
 tab=readcases(name)
 lbl=readcases(sin)
 assert np.array_equal(np.array([int(t['key']) for t in lbl]),ids)
 assert np.array_equal(readx(sin,'input'),readx(name,15)[ids])
 b=summarize(sin,force)
 dc,dr,dcv,dstart,dend=stats(b,0.,10000.)
 pc,pr,pcv,pstart,pend=stats(b,10000.,20000.)
 delayed=stats(b,10250.,20000.)[0]
 pc1=stats(b,11000.,20000.)[0]
 poststable=stats(b,18000.,20000.)[0]==0
 on=b['flags']==0
 main=on&(dc>0)&(pc>=2)
 strong=main&(dc>=20)&(delayed>=2)
 central=strong&poststable&(pc1>0)
 # At standard gCaL, same Kr/exchanger/uptake: require a spontaneously active
 # reference with full action potentials. Do not count those as silent controls.
 parent=np.arange(4000,5000)[ids%1000]
 parent_count,parent_rate,parent_cv,_,_=stats(a,25000,35000)
 parent_ok=valid[parent]&(parent_count[parent]>=15)&(parent_rate[parent]>=1.5)&(parent_rate[parent]<=4.5)&(parent_cv[parent]<.10)&(a['vmin'][parent,25:].min(1)<-40.)&(a['vmax'][parent,25:].max(1)>0.)&(ids<4000)
 strict=central&parent_ok
 init=readx(sin,'input');sw=readx(sin,10);end=readx(sin,'end')
 # Measured against both immediately preceding baseline and unstimulated state at same time.
 ns0=init[:,10];nsd=sw[:,10];nsctl=readx(name,25)[ids,10]
 ratio=(nsd-nsctl)
 results=dict(arch=arch,n_grid=n,valid=int(valid.sum()),baseline_no_crossings=int(((pre==0)&valid).sum()),
   pre_and_sham_silent=len(ids),stim_valid=int(on.sum()),stimulated_at_least_one=int((on&(dc>0)).sum()),at_least_20=int((on&(dc>=20)).sum()),
   response=int(main.sum()),robust=int(strong.sum()),transient=int(central.sum()),parent_reference=int((parent_ok&on).sum()),strict=int(strict.sum()),
   response_among_eligible_active=float(main.sum()/max((on&(dc>0)).sum(),1)),sr_increased=int((main&(ratio>0)).sum()),loaded_transient=int((central&(ratio>0)).sum()))
 print(results,flush=True)
 rows=[]
 rev=np.full(n,-1,int);rev[ids]=np.arange(len(ids))
 for i,r in enumerate(tab):
  z=rev[i]; t=dict(r)
  t.update(valid=int(valid[i]),baseline=int(pre[i]),sham_AP=int(mm[i,15:].sum()),eligible=int(silent[i]),
    pre_last_s_mean_CaNSR=a['nmean'][i,14],pre_min_Vm=a['vmin'][i,5:15].min(),pre_max_Vm=a['vmax'][i,5:15].max())
  if z>=0:
   t.update(excluded=int(not on[z]),stim_AP=int(dc[z]),post_AP=int(pc[z]),post_after_250ms=int(delayed[z]),post_after_1s=int(pc1[z]),
    first_post_ms=pstart[z],last_post_ms=pend[z],pre_store=ns0[z],end_stim_store=nsd[z],matched_sham_store=nsctl[z],
    final_store=end[z,10],delta_store=ratio[z],post_now_min_Vm=b['vmin'][z,10:].min(),post_now_max_Vm=b['vmax'][z,10:].max(),
    response=int(main[z]),robust=int(strong[z]),transient=int(central[z]),parent_ok=int(parent_ok[z]),strict=int(strict[z]),
    parent_rate=parent_rate[parent[z]],parent_cv=parent_cv[parent[z]],stim_final_crossing_ms=dend[z],
    post_AP_minus10=int(b['counts'][z,10:,1].sum()),post_AP_minus20=int(b['counts'][z,10:,2].sum()))
  rows.append(t)
 fields=list(rows[ids[0]])
 with open('results/screen_'+arch+'.csv','w',newline='') as f:
  wr=csv.DictWriter(f,fieldnames=fields);wr.writeheader();wr.writerows(rows)
 dump('results/screen_'+arch+'.json',results)
 np.savez_compressed(path(sin)/'class.npz',keys=ids,valid=on,stim=dc,post=pc,main=main,strong=strong,central=central,
  parent_ok=parent_ok,strict=strict,ns0=ns0,nsd=nsd,nsctl=nsctl,delay=delayed,last=pend)
 return results
if __name__=='__main__':
 for a in sys.argv[1:]:
  if a.startswith('grid_'):summarize(a)
  else:screen_report(a)
