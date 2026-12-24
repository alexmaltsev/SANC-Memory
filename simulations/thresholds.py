"""Eligibility checks at alternate detection thresholds, and matched intervention counts.
An evoked AP and at least two recovery APs remain necessary in all variants.
"""
from screen_analysis import *
def analyze_thresholds():
 rows=[];details=[]
 for name in ['minimal','minus3','full']:
  g=summarize('grid_'+name);d=summarize('sine_'+name)
  z=np.load(path('sine_'+name)/'class.npz')
  ctrl={int(r['key']):r for r in csv.DictReader(open('results/single_controls'+('' if name=='minimal' else '_'+name)+'.csv'))}
  pre_max=g['vmax'][z['keys'],5:].max(1)
  for th,idx in [(0,0),(-10,0),(-20,0),(-30,0),(-10,1),(-20,2)]:
   ref=pre_max<th
   assert ref.sum()==(g['vmax'][:,5:].max(1)<th).sum()
   val=ref&z['valid']
   stim=val&(d['counts'][:,:10,idx].sum(1)>0)
   post=stim&(d['counts'][:,10:,idx].sum(1)>=2)
   eligible=[ctrl[k] for k in z['keys'][post] if k in ctrl]
   # Existing reset counts refer to 0 mV. Do not impute controls for newly qualifying sets.
   rec=dict(arch=name,maximum_control_below_mV=th,detection_mV=[0,-10,-20][idx],quiet=ref.sum(),valid=val.sum(),activated=stim.sum(),response=post.sum(),
     primary_intersection=(post&z['main']).sum(),newly_included=(post&~z['main']).sum(),lost=(z['main']&~post).sum())
   for k in ['network_reset','junction_reset','reset','transfer','pump_off_post','delayed']:
    rec[k+'_at_least2']=sum(int(v[k])>=2 for v in eligible) if idx==0 else None
   rows.append(rec)
  for i in np.where(z['main'])[0]:
   k=int(z['keys'][i]);r=ctrl[k]
   details.append(dict(arch=name,key=k,control_min_mV=g['vmin'][k,5:].min(),control_max_mV=pre_max[i],
     baseline_upcrossings_minus20mV=int(g['counts'][k,5:15,2].sum()),sham_upcrossings_minus20mV=int(g['counts'][k,15:,2].sum()),
     control_below_minus20mV=int(pre_max[i]<-20.),stim_AP=z['stim'][i],post_AP=z['post'][i],network_reset=r['network_reset'],pump_off_post=r['pump_off_post'],transfer=r['transfer']))
 write('results/thresholds.csv',rows);write('results/quiet_control.csv',details)
 print([(r['arch'],r['activated'],r['response'],r['network_reset_at_least2']) for r in rows if r['maximum_control_below_mV']==-20 and r['detection_mV']==0])
if __name__=='__main__':analyze_thresholds()
