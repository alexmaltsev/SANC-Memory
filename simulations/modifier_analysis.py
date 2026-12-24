from screen_analysis import *
def report():
 a=summarize('mod_sham')
 b=summarize('mod_drive')
 before=(a['flags']==0)
 sat=np.flatnonzero(before)
 assert np.array_equal(readx('mod_drive','input'),readx('mod_sham',15)[sat])
 plans=readcases('mod_sham');idxmap=np.full(len(plans),-1,int);idxmap[sat]=np.arange(len(sat))
 field=readp('mod_sham')
 eligible=before&(a['vmax'][:,5:].max(1)<0)
 stim=stats(b,0,10000)[0]
 post=stats(b,10000,20000)[0]
 delay=stats(b,10250,20000)[0]
 stop=stats(b,18000,20000)[0]
 one=stats(b,11000,20000)[0]
 baseline,br,bcv,_,_=stats(a,5000,15000)
 sham=stats(a,25000,35000)[0]
 nsr1=readx('mod_drive',10)[:,10];nsr0=readx('mod_sham',25)[:,10]
 results=[];summary=[]
 for i,t in enumerate(plans):
  z=idxmap[i];r=dict(t)
  ok=z>=0 and b['flags'][z]==0
  response=ok and eligible[i] and stim[z]>=1 and post[z]>=2
  robust=response and stim[z]>=20 and delay[z]>=2
  r.update(valid=int(ok),eligible=int(ok and eligible[i]),baseline=baseline[i],reference_rate=br[i],reference_cv=bcv[i],sham_post=sham[i],stim_APs=stim[z] if ok else None,post_APs=post[z] if ok else None,
    delayed_APs=delay[z] if ok else None,post_NSR_gain=nsr1[z]-nsr0[i] if ok else None,activated=int(ok and eligible[i] and stim[z]>=1),response=int(response),robust=int(robust),transient=int(robust and stop[z]==0 and one[z]>0))
  results.append(r)
 write('results/modifiers_all.csv',results)
 for label in dict.fromkeys(v['variant'] for v in plans if int(v['key'])>=0):
  subset=[r for r in results if r['variant']==label and int(r['key'])>=0]
  ref=[r for r in results if r['variant']=='minimum']
  assert [r['key'] for r in subset]==[r['key'] for r in ref]
  totals={k:sum(v[k] for v in subset) for k in ('valid','eligible','activated','response','robust','transient')}
  matches=[(v,r) for v,r in zip(subset,ref) if v['activated'] and r['activated']]
  rem=dict(n=len(matches),more_APs=sum(v['post_APs']>r['post_APs'] for v,r in matches),
     fewer_APs=sum(v['post_APs']<r['post_APs'] for v,r in matches),median_difference=np.median([v['post_APs']-r['post_APs'] for v,r in matches]) if matches else None)
  summary.append(dict(variant=label,total=len(subset),**totals,**rem))
  print(label,totals,'paired',rem,flush=True)
 write('results/modifier_summary.csv',summary)
 write('results/anchors.csv',[r for r in results if int(r['key'])<0])
 # Compare the 108 unchanged combinations to the earlier factorial result.
 grids={k:list(csv.DictReader(open(f'results/screen_{k}.csv'))) for k in ('minimal','minus3','full') if Path(f'results/screen_{k}.csv').is_file()}
 audits={}
 for k,tab in grids.items():
  use=[r for r in results if r['variant']==('minimum' if k=='minimal' else k)]
  orig=[tab[int(r['key'])] for r in use]
  has_control=lambda z: z['eligible']=='1' and z['excluded']=='0'
  joint=[(r,z) for r,z in zip(use,orig) if r['eligible'] and has_control(z)]
  audits[k]=dict(n=len(use),matching_eligible=sum(int(has_control(z))==r['eligible'] for r,z in zip(use,orig)),joint=len(joint),
   matching_post=sum(int(z['post_AP'])==r['post_APs'] for r,z in joint),matching_stim=sum(int(z['stim_AP'])==r['stim_APs'] for r,z in joint))
 dump('checks/modifier_validation.json',audits);print(audits,flush=True)
if __name__=='__main__':report()
