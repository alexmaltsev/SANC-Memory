"""Volume dependence in the preselected Figure 10 example. GPU trace extraction and an adaptive check."""
from screen_analysis import *
def selected():
 inputs=readcases('matched_drive')
 assert len(inputs)==len(readcases('matched_ref'))
 ids={r['arm']:j for j,r in enumerate(inputs) if int(r['key'])==3355}
 assert set(ids)>={'Vfixed0.5','reference','Vfixed2'}
 return [ids[t] for t in ['Vfixed0.5','Vfixed0.75','reference','Vfixed1.25','Vfixed1.5','Vfixed2']]
def extract():
 idx=selected()
 def data(k):
  x=np.concatenate([v[:,idx].copy() for v in eachsec(k)],0)
  ca=np.concatenate([v[:,0,idx].copy() for v in eachsec(k,'ca')],0)
  xf=readx(k,'end')[idx]
  return np.vstack([x,xf[:,0]]),np.vstack([ca,xf[:,10]])
 a,b=data('matched_ref')
 c,d=data('matched_drive')
 v=np.vstack([a[5000:15000],c])
 nsr=np.vstack([b[500:1500],d])
 assert v.shape==(30001,6) and nsr.shape==(3001,6)
 np.testing.assert_allclose(v[:,2],np.load('results/example.npz')['V'][1],atol=.000001)
 ns0=readx('matched_ref',15)[idx,10];ns1=readx('matched_drive',10)[idx,10]
 rates=readx('matched_ref','input')[idx,31]*1000
 vols=readp('matched_ref')[idx,8]
 np.testing.assert_allclose(rates*vols,14.4,rtol=1e-13)
 t=np.arange(len(v))*.001;tc=np.arange(len(nsr))*.01
 s=stats(summarize('matched_drive'),10000,20000)
 q=stats(summarize('matched_drive'),0,10000)
 sh=stats(summarize('matched_ref'),5000,35000)
 assert (sh[0][idx]==0).all()
 assert (q[0][idx]==20).all()
 out=[]
 for j,i in enumerate(idx):
  out.append(dict(volume=vols[j],pump=rates[j],pre=ns0[j],offset=ns1[j],Ca_NSR_end=nsr[-1,j],driven=int(q[0][i]),post=int(s[0][i]),last_ms=float(s[4][i])))
 write('results/volume_example.csv',out)
 np.savetxt('results/volume_example_vm.csv.gz',np.column_stack([t,v]),comments='',delimiter=',',fmt='%.17g',header='time_s,'+','.join(f'V{f:g}_mV' for f in vols))
 np.savetxt('results/volume_example_ca.csv',np.column_stack([tc,nsr]),comments='',delimiter=',',fmt='%.17g',header='time_s,'+','.join(f'V{f:g}_mM' for f in vols))
 print('GPU',[(r['volume'],r['post'],round(r['last_ms'])) for r in out],flush=True)
def adaptive():
 from verify_cell import segment,initial,up,P0
 tab=list(csv.DictReader(open('results/volume_example.csv')))
 cond=[]
 for v in tab:
  scale=float(v['volume']);kw=dict(p=P0/scale,vol=scale)
  x=initial[:29].copy();warm=segment(x,15000,**kw)
  quiet=segment(warm[-1],20000,**kw)
  evoked=segment(warm[-1],amp=20,**kw)
  post=segment(evoked[-1],**kw)
  if scale==1:standard=evoked[-1].copy()
  hit=up(post)
  row=dict(volume=scale,baseline=len(up(warm[10000:])),no_stim=len(up(quiet)),stim=len(up(evoked)),post=len(hit),last_ms=hit[-1] if hit else None,CaNSR=evoked[-1,10],GPU_post=int(v['post']))
  print('Adaptive',row,flush=True);cond.append(row)
 # A separate amount-changing intervention. Impose the same concentrations and gates at offset.
 for row in cond:
  scale=row['volume']
  alt=segment(standard,p=P0/scale,vol=scale)
  row['common_initial_state_post']=len(up(alt))
 write('results/volume_example_adaptive.csv',cond)
if __name__=='__main__':
 if 'adaptive' not in sys.argv:extract()
 if 'extract' not in sys.argv:adaptive()
