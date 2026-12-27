from pathlib import Path
import csv,numpy as np
w=Path(__file__).resolve().parent
D=w/'results'
def rows(n):
 with open(D/(n+'.csv'),encoding='utf8') as f:return list(csv.DictReader(f))
def events(v):
 i=np.flatnonzero((v[:-1]<=0)&(v[1:]>0))
 t=i-v[i]/(v[i+1]-v[i])
 assert np.all(np.diff(t)>=100)
 return t
def holding():
 a=rows('three_hz');b=rows('fine_full')
 assert len(a)==387 and len(b)==183
 f=[r for r in a if r['arch']=='full']
 for r,s in zip(f,b):
  assert (r['bias'],r['key'])==(s['bias'],s['key'])
  if r['dormant']!=s['dormant']:
   assert (r['bias'],r['key'])==('10','2686') and s['post']=='26' and r['dormant']=='0';continue
  assert (int(r['post'] or 0)>=2)==(int(s['post'] or 0)>=2)
 for mode,count,total in [(5,15,15),(10,31,18)]:
  z=[r for r in f if int(r['bias'])==mode and r['dormant']=='1']
  assert len(z)==count and all(r['every']=='1' for r in z)
  mem=[r for r in z if int(r['post'])>=2]
  assert len(mem)==total and all(int(r['off_post'])<2 and int(r['off_every'])==1 for r in mem)
  assert sum(int(r['reset_nsr'])>=2 for r in mem)==int(mode==5)
 assert len(rows('at_offset'))==120
 for r in rows('at_offset'):
  exception=r['key'] in ('2667','2859')
  assert (int(r['post'])>=2)==(exception or r['after']=='5')
  assert (int(r['control_APs'])>0)==(r['key']=='2667' and r['during']=='10' and r['after']=='5')

def channels():
 for a,b in zip(rows('isoforms'),rows('iso_fine')):
  assert all(a[k]==b[k] for k in ['bias','frac','reference_AP','dormant','post','reset_nsr'])

def ach():
 for k in ['map','square','finer','quarter','middle','late','strong']:
  x=dict(np.load(D/(k+'.npz')))
  count=lambda tag:np.array([len(events(v)) for v in x[tag][:,:,0].T])
  assert np.all(count('normal')==(0 if k=='strong' else 10))
  assert max(count('no_pump'))<=1 and max(count('restored'))<=1
  if k=='map':
   assert np.all(count('no_pump')==0) and np.all(count('disconnected')[~x['fc']]==13) and max(count('disconnected')[x['fc']])==1
   assert np.all(count('normal_wash')==13) and np.all(count('no_pump_wash')==11)
   assert np.all(count('acute')==1)
   assert all(sum(events(v)>=5000)==16 for v in x['normal_pre'][:,:,0].T)
   assert all(sum(events(v)>=5000)==13 for v in x['no_pump_pre'][:,:,0].T)
 v=dict(np.load(D/'map.npz'));fc=v['fc']
 edge=[(i,j) for i in range(25) if fc[i] for j in range(25) if not fc[j] and abs(i//5-j//5)+abs(i%5-j%5)==1]
 assert len(edge)==12
 tr=np.concatenate((v['normal_pre'][:-1],v['normal']))[:,:,0]
 g=np.mean(np.array([.6*(tr[:,j]-tr[:,i]) for i,j in edge]),axis=0)
 ev=events(tr[:,12]);corner=events(tr[:,0]);tt=np.arange(len(g))
 beats=[]
 for q in ev[ev>=5000]:
  if 10000<=q<10150:continue
  i=np.flatnonzero((tt>=q-150)&(tt<q-50))
  assert len(i)==100
  beats.append(['ACh' if q>=10000 else 'baseline',q-10000,corner[corner>=q][0]-q,float(g[i].mean())])
 for phase in ['baseline','ACh']:
  x=[l[3] for l in beats if l[0]==phase]
  print(phase,len(x),min(x),max(x),np.mean(x))
 times=np.vstack([events(z) for z in v['normal'][:,:,0].T])
 assert np.all(np.argmin(times,axis=0)==12)
 print('Delays to corner, ms',min(times[0]-times[12]),max(times[0]-times[12]))
 with open(D/'fig13_junctions.csv','w',newline='') as h:
  out=csv.writer(h);out.writerow(['phase','central_crossing_ms_from_ACh','delay_corner_ms','mean_pA_inward_per_junction_150_to_50_ms_before_crossing']);out.writerows(beats)
 print('Validated')
if __name__=='__main__':
 import sys
 checks={'holding':holding,'channels':channels,'ach':ach}
 for name in sys.argv[1:] or checks:
  checks[name]()
