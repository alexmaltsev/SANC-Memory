"""Factorial test of SR volume and total uptake with no selection on presence of memory."""
from screen_analysis import *
from itertools import combinations
arms=[('V0.5',.5,1.),('V2',2.,1.),('Vfixed0.5',.5,2.),('Vfixed2',2.,.5)]
def launch_volume():
 x=readx('grid_minimal','input')
 p=readp('grid_minimal')
 assert x.shape==(10000,33) and (p[:,8]==1.).all()
 allx=[];allp=[];cases=[]
 for tag,size,pump in arms:
  z=x.copy();q=p.copy()
  z[:,31]*=pump;q[:,8]=size
  allx.append(z);allp.append(q)
  cases.extend(dict(arm=tag,key=i,volume=size,pump_factor=pump) for i in range(10000))
 n='volume_sham'
 launch(n,np.vstack(allx),np.vstack(allp),cases,35,us=5,rec=500)
 use=(invalid(n)==0)
 for j,vals in enumerate(eachsec(n)):
  if j>=5:use&=vals.max(0)<0
 print('Volume grid eligible',use.reshape(4,-1).sum(1),flush=True)
 q=readp(n)[use];q[:,10:]=[20,4]
 launch('volume_drive',readx(n,15)[use],q,[c for c,v in zip(cases,use) if v],20,drive=10,us=5,rec=500)
def table(g,d):
 a=summarize(g);b=summarize(d)
 tab=readcases(g);stimtab=readcases(d)
 def key(r):return r.get('arm','reference'),int(r['key'])
 toidx={key(r):i for i,r in enumerate(tab)}
 selected={key(r):i for i,r in enumerate(stimtab)}
 assert len(toidx)==len(tab) and len(selected)==len(stimtab)
 vx=a['vmax'][:,5:].max(1)
 quiet=(a['flags']==0)&(vx<0)
 valid=b['flags']==0
 drive=stats(b,0,10000)[0];post=stats(b,10000,20000)[0]
 delayed=stats(b,10250,20000)[0];one=stats(b,11000,20000)[0];tail=stats(b,18000,20000)[0]
 stimstate=readx(d,10);base=readx(g,25)
 sx=readx(g,15)
 assert np.array_equal(sx[[toidx[key(r)] for r in stimtab]],readx(d,'input'))
 col=[]
 for i,v in enumerate(tab):
  j=selected.get(key(v),-1)
  assert not quiet[i] or j>=0
  tested=bool(quiet[i] and j>=0 and valid[j])
  active=tested and drive[j]>0
  respond=active and post[j]>=2
  sustained=respond and delayed[j]>=2 and drive[j]>=20 and one[j]>0 and tail[j]==0
  row=dict(arm=v.get('arm','reference'),key=int(v['key']),volume=float(v.get('volume',1.)),pump_factor=float(v.get('pump_factor',1.)),
   control_valid=int(a['flags'][i]==0),control_max_mV=vx[i] if a['flags'][i]==0 else None,quiet=int(quiet[i]),drive_valid=int(tested),activated=int(active),
   evoked=int(drive[j]) if tested else None,post=int(post[j]) if tested else None,post_after250=int(delayed[j]) if tested else None,post_after1s=int(one[j]) if tested else None,
   response=int(respond),transient=int(sustained),unstimulated_NSR=base[i,10] if tested else None,stimulated_NSR=stimstate[j,10] if tested else None)
  col.append(row)
 return col
def report():
 ref=table('fine_min_sham','fine_min_sine')+table('fine_rest_sham','fine_rest_sine')
 ref.sort(key=lambda r:r['key'])
 primary=list(csv.DictReader(open('results/step_minimal.csv')))
 assert [r['key'] for r in ref]==list(range(10000))
 for r,u in zip(ref,primary):
  assert (r['drive_valid'],r['response'],r['transient'])==tuple(int(u[k]) for k in ['drive_valid','response','transient'])
 whole=ref+table('volume_sham','volume_drive')
 d={s:[r for r in whole if r['arm']==s] for s in ['reference']+[x[0] for x in arms]}
 assert all([r['key'] for r in sample]==list(range(10000)) for sample in d.values())
 summary=[];same=[];contrasts=[]
 for th in [0,-20]:
  for tag,values in d.items():
   ctrl=[r for r in values if r['control_valid']]
   q=[v for v in ctrl if v['control_max_mV']<th]
   ok=[v for v in q if v['drive_valid']]
   e=[v for v in ok if v['activated']]
   m=sum(v['response'] for v in e)
   rec=dict(arm=tag,control_below_mV=th,n=len(values),control_valid=len(ctrl),control_quiet=len(q),drive_valid=len(ok),drive_excluded=len(q)-len(ok),
    activated=len(e),response=m,delayed=sum(v['post_after250']>=2 for v in e),transient=sum(v['transient'] for v in e),response_per_activated=m/len(e))
   summary.append(rec);print(rec,flush=True)
  for scheme in ['V','Vfixed']:
   tags=[scheme+'0.5','reference',scheme+'2']
   use=[k for k in range(10000) if all(d[t][k]['activated'] and d[t][k]['control_max_mV']<th for t in tags)]
   for t in tags:
    cells=[d[t][k] for k in use]
    val=[r['post'] for r in cells]
    same.append(dict(strategy=scheme,arm=t,control_below_mV=th,n=len(use),memory=sum(r['response'] for r in cells),
     delayed=sum(r['post_after250']>=2 for r in cells),transient=sum(r['transient'] for r in cells),median_AP=np.median(val),mean_AP=np.mean(val),APs=sum(val)))
   for t,u in combinations(tags,2):
    diff=np.array([d[u][k]['post']-d[t][k]['post'] for k in use])
    contrasts.append(dict(strategy=scheme,control_below_mV=th,larger=u,smaller=t,n=len(use),more=(diff>0).sum(),fewer=(diff<0).sum(),same=(diff==0).sum(),
     median_delta=np.median(diff),mean_delta=diff.mean(),gained=sum(d[u][k]['response'] and not d[t][k]['response'] for k in use),
     lost=sum(d[t][k]['response'] and not d[u][k]['response'] for k in use),retained=sum(d[t][k]['response'] and d[u][k]['response'] for k in use)))
 write('results/volume_grid.csv',whole)
 write('results/volume_summary.csv',summary)
 write('results/volume_common.csv',same)
 write('results/volume_pairs.csv',contrasts)
 print('Each grid has 10,000 unselected parameter settings. Common membership',same[:6],flush=True)
if __name__=='__main__':launch_volume();report()
