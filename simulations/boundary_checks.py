"""Independently evaluate the 13 substitutions whose response class differed between Euler steps.
The original coarse and fine results remain in the tables regardless of this check.
"""
from independent import *
from concurrent.futures import ProcessPoolExecutor
def evaluate(r):
 arch=r['arch'];key=int(r['key'])
 factors=(np.array(list(r['key'].zfill(4)),int)/5.+.2)
 x=boot();x[30]=.464*factors[0];x[31]=.012*factors[3]
 p=knobs(arch,kr=factors[1],ncx=factors[2])
 c=np.ascontiguousarray([x[31],x[30],*p[:9]])
 warm=run(x[:29],c,15000)
 rest=run(warm[-1],c,20000);stim=run(warm[-1],c,10000,20.);post=run(stim[-1],c)
 dest=r['intervention']
 if dest=='transfer':
  new=rest[20000].copy();new[[5,9,10]]=stim[-1,[5,9,10]]
 elif dest=='junction_reset':
  new=stim[-1].copy();new[[5,9]]=rest[20000,[5,9]]
 else:raise ValueError(dest)
 altered=run(new,c)
 net=stim[-1].copy();net[10]=rest[20000,10];netpost=run(net,c)
 get=lambda y:len(events(y))
 v=get(altered);ct=get(post);nr=get(netpost)
 record=dict(arch=arch,key=key,intervention=dest,coarse=int(r['coarse_'+dest]),fine=int(r[dest]),adaptive=v,
  adaptive_matches_coarse=int((v>=2)==(int(r['coarse_'+dest])>=2)),adaptive_matches_fine=int((v>=2)==(int(r[dest])>=2)),quiet=int(max(warm[10000:,0].max(),rest[:,0].max())<0),
  stim_count=get(stim),coarse_post=int(r['coarse_post']),fine_post=int(r['post']),adaptive_post=ct,
  coarse_network_reset=int(r['coarse_network_reset']),fine_network_reset=int(r['network_reset']),adaptive_network_reset=nr)
 print(arch,key,dest,record['coarse'],record['fine'],v,flush=True)
 return record
def main():
 inp=list(csv.DictReader(open('results/step_controls.csv')))
 groups=[]
 for col in ['network_reset','reset','pump_off_post','transfer','junction_reset']:
  groups.extend([dict(**r,intervention=col) for r in inp if (int(r['coarse_'+col])>=2)!=(int(r[col])>=2)])
 assert len(groups)==13 and set(v['intervention'] for v in groups)=={'transfer','junction_reset'}
 with ProcessPoolExecutor(max_workers=3) as ex:rows=list(ex.map(evaluate,groups))
 write('results/boundary_checks.csv',rows)
 print('adaptive criterion matches coarse/fine',sum(r['adaptive_matches_coarse'] for r in rows),sum(r['adaptive_matches_fine'] for r in rows),flush=True)
if __name__=='__main__':main()
