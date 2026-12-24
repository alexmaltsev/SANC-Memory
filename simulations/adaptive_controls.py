"""Adaptive CellML replication of the complete set of positive Euler parameter combinations.
See analysis/numerical_controls.md. Each row is calculated independently of GPU checkpoints.
"""
import os
for var in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[var]='1'
from independent import *
from concurrent.futures import ProcessPoolExecutor,as_completed
import time
archs=['minimal','minus3','full']
fields=['during','post','delayed','network_reset','junction_reset','reset','transfer','pump_off_during','pump_off_post']
def configs(r):
 scale=np.array(list(str(r['key']).zfill(4)),int)/5.+.2
 x=boot();x[30]=.464*scale[0];x[31]=.012*scale[3]
 p=knobs(r['arch'],kr=scale[1],ncx=scale[2])
 return x[:29].copy(),np.ascontiguousarray([x[31],x[30],*p[:9]])
def guarded(y):
 assert y[:,0].min()>=-160. and y[:,0].max()<=100.
 assert abs(y[:,25:29].sum(1)-1.).max()<1.e-6
 return y
def classify(first,second):
 e=events(np.vstack([first[:-1],second]))
 return sum(t<10000 for t in e),sum(t>=10000 for t in e),sum(t>=10250 for t in e),sum(t>=11000 for t in e),sum(t>=18000 for t in e)
def compute(r):
 x,p=configs(r)
 pre=guarded(run(x,p,15000))
 no=guarded(run(pre[-1],p,20000))
 s0=no[20000].copy()
 drive=guarded(run(pre[-1],p,amp=20))
 s1=drive[-1].copy()
 post=guarded(run(s1,p))
 dd,pp,late,one,last=classify(drive,post)
 peak=max(pre[10000:,0].max(),no[:,0].max())
 out=dict(arch=r['arch'],key=int(r['key']),control_peak_mV=peak,quiet=int(peak<0),during=dd,post=pp,delayed=late,after1=one,in_final2=last,
          memory=int(peak<0 and dd>=1 and pp>=2),stimulated_CaNSR=s1[10],control_CaNSR=s0[10])
 for name,recipient,source,components in [('network_reset',s1,s0,[10]),('junction_reset',s1,s0,[5,9]),('reset',s1,s0,[5,9,10]),('transfer',s0,s1,[5,9,10])]:
  v=recipient.copy();v[components]=source[components]
  recovery=guarded(run(v,p))
  out[name]=len(events(recovery))
 po=p.copy();po[0]=0.
 oc=guarded(run(pre[-1],po,amp=20))
 orc=guarded(run(oc[-1],po))
 lo,lp,*_=classify(oc,orc)
 out.update(pump_off_during=lo,pump_off_post=lp)
 for key in fields:
  out['coarse_'+key]=int(r['coarse_'+key]);out['fine_'+key]=int(r[key])
 return out
def summarize_adaptive(records):
 write('results/adaptive_controls.csv',records)
 outputs=[]
 for arch in archs:
  rows=[r for r in records if r['arch']==arch]
  assert len(rows)==dict(minimal=219,minus3=399,full=69)[arch]
  confirmed=[v for v in rows if v['memory']]
  print('Adaptive',arch,len(confirmed),'of',len(rows),'sets',flush=True)
  for cohort,group in [('selected',rows),('confirmed',confirmed)]:
   for key in fields:
    a=np.array([r[key] for r in group])
    b=np.array([r['coarse_'+key] for r in group])
    c=np.array([r['fine_'+key] for r in group])
    threshold=1 if key in ('during','pump_off_during') else 2
    outputs.append(dict(arch=arch,cohort=cohort,n=len(group),endpoint=key,threshold=threshold,coarse=(b>=threshold).sum(),fine=(c>=threshold).sum(),
     adaptive=(a>=threshold).sum(),exact_count_coarse=(a==b).sum(),exact_count_fine=(a==c).sum(),
     disagreement_coarse=((a>=threshold)!=(b>=threshold)).sum(),disagreement_fine=((a>=threshold)!=(c>=threshold)).sum()))
 write('results/adaptive_summary.csv',outputs)
def main(workers=5):
 t=time.monotonic()
 inp=list(csv.DictReader(open('results/step_controls.csv')))
 assert len(inp)==687
 control=Path('checks/adaptive_progress');control.mkdir(exist_ok=True,parents=True)
 # Cache only within the same version. Results may be recomputed in any order.
 def h(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
 fingerprint='|'.join(h(q) for q in [__file__,'source/cellml_rhs.cpp','reference/paper.cellml','independent.py','generate_generic.py','results/step_controls.csv'])
 cache=control/hashlib.sha256(fingerprint.encode('ascii')).hexdigest()[:12]
 cache.mkdir(exist_ok=True)
 def target(i):return cache/(str(i).zfill(4)+'.json')
 outputs=[None]*len(inp)
 jobs={}
 with ProcessPoolExecutor(max_workers=workers) as pool:
  for i,r in enumerate(inp):
   if target(i).exists():outputs[i]=json.loads(target(i).read_text(encoding='utf8'))
   else:jobs[pool.submit(compute,r)]=i
  done=len(inp)-len(jobs)
  for future in as_completed(jobs):
   i=jobs[future]
   try:
    result=future.result()
   except Exception as error:
    print('Error at',i,inp[i]['arch'],inp[i]['key'],repr(error),flush=True)
    continue
   outputs[i]=result
   tmp=target(i).with_suffix('.tmp')
   dump(tmp,result);tmp.replace(target(i))
   done+=1
   if done%20==0 or done<=3 or done==len(inp):
    print(done,'of',len(inp),'checked at',round(time.monotonic()-t,1),'s, last key',result['arch'],result['key'],flush=True)
 for q,i in zip(outputs,inp):assert q is not None and (q['arch'],q['key'])==(i['arch'],int(i['key'])),i
 summarize_adaptive(outputs)
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 5)
