"""Complete the 0.005 ms check of all 10,000 points in model #1 without repeating prior paired checks."""
from screen_analysis import *
import sys
def prepare(run):
 chosen='fine_min_sham';dn='fine_min_sine'
 g='grid_minimal'
 already=set(int(i['key']) for i in readcases(chosen))
 ids=np.array([j for j in range(10000) if j not in already])
 nm='fine_rest_sham'
 labels=[dict(key=i,group='remaining') for i in ids]
 if run:launch(nm,readx(g,'input')[ids],readp(g)[ids],labels,35,us=5,rec=500)
 a=summarize(nm)
 z=(a['flags']==0)&(a['vmax'][:,5:].max(1)<0)
 p=readp(nm)[z];p[:,10]=20.;p[:,11]=4.
 if run:launch('fine_rest_sine',readx(nm,15)[z],p,[v for v,inc in zip(labels,z) if inc],20,drive=10,us=5,rec=500)
 return ids
def results():
 records=[None]*10000
 for prefix in ('fine_min','fine_rest'):
  a=summarize(prefix+'_sham'); b=summarize(prefix+'_sine')
  x=readcases(prefix+'_sham'); y=readcases(prefix+'_sine')
  keys=np.array([int(j['key']) for j in x])
  js=np.array([int(j['key']) for j in y])
  mask=(a['flags']==0)&(a['vmax'][:,5:].max(1)<0.)
  bykey=dict((int(row['key']),i) for i,row in enumerate(y))
  ok=b['flags']==0
  driven=stats(b,0,10000)[0];post=stats(b,10000,20000)[0]
  guard=stats(b,10250,20000)[0];first=stats(b,10000,20000)[3]
  late=stats(b,18000,20000)[0];delayed=stats(b,11000,20000)[0]
  assert np.array_equal(readx(prefix+'_sham',15)[np.where(np.isin(keys,js))[0]],readx(prefix+'_sine','input'))
  for k,key in enumerate(keys):
   i=bykey.get(key,-1);assert not mask[k] or i>=0
   resp=(i>=0 and mask[k] and post[i]>=2 and driven[i]>=1 and ok[i])
   strong=resp and guard[i]>=2 and driven[i]>=20
   transient=strong and late[i]==0 and delayed[i]>0
   records[key]=dict(key=key,baseline_valid=int(a['flags'][k]==0),quiet=int(mask[k]),drive_valid=int(i>=0 and mask[k] and ok[i]),drive=driven[i] if i>=0 and ok[i] else '',post=post[i] if i>=0 and ok[i] else '',response=int(resp),robust=int(strong),transient=int(transient))
 assert all(i is not None for i in records)
 write('results/step_minimal.csv',records)
 original=list(csv.DictReader(open('results/screen_minimal.csv')))
 stat={k:sum(r[k] for r in records) for k in ('baseline_valid','quiet','drive_valid','response','robust','transient')}
 stat['activated']=sum(r['drive_valid']==1 and r['drive']>0 for r in records)
 stat['both_positive']=sum(r['response'] and q['response']=='1' for r,q in zip(records,original))
 stat['new_positive']=[i for i,(r,q) in enumerate(zip(records,original)) if r['response'] and q['response']!='1']
 stat['lost_positive']=[i for i,(r,q) in enumerate(zip(records,original)) if not r['response'] and q['response']=='1']
 dump('results/step_minimal.json',stat);print(stat,flush=True)
if __name__=='__main__':
 prepare(True)
 results()
