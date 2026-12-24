"""Numerical check. Retest all originally positive settings in the two other models at
0.005 ms and perform the same interventions at the finer time step in all three models."""
from screen_analysis import *
from collections import Counter
def resources():
 groups=['minimal','minus3','full']
 raw=[];cells=[];params=[]
 for arch in groups:
  label='single_controls'+('' if arch=='minimal' else '_'+arch)
  r=list(csv.DictReader(open('results/'+label+'.csv')))
  keys=[int(i['key']) for i in r]
  raw.extend([dict(arch=arch,key=key) for key in keys])
  cells.append(readx('grid_'+arch,'input')[keys]);params.append(readp('grid_'+arch)[keys])
 assert len(raw)==687
 return raw,np.vstack(cells),np.vstack(params)
def collect():
 labels,x,p=resources()
 nm='fine_other'
 launch(nm+'_sham',x[219:],p[219:],labels[219:],35,us=5,rec=500)
 assert not invalid(nm+'_sham').any()
 configs=p.copy();configs[:,10:]=[20,4]
 launch(nm+'_sine',readx(nm+'_sham',15),configs[219:],labels[219:],20,drive=10,us=5,rec=500)
 f='fine_min'
 first=np.array([i for i,v in enumerate(readcases(f+'_sine')) if v['group']=='primary'])
 assert len(first)==219
 assert [int(c['key']) for c in readcases(f+'_sham') if c['group']=='primary']==[x['key'] for x in labels[:219]]
 def read(t,s):
  return np.vstack([readx(f+'_'+t,s)[first],readx(nm+'_'+t,s)])
 assert np.array_equal(read('sham','input'),x)
 assert np.array_equal(read('sham',15),read('sine','input'))
 assert np.array_equal(np.vstack((readp(f+'_sine')[first],readp(nm+'_sine'))),configs)
 assert not np.any(invalid(f+'_sine')[first]) and not np.any(invalid(nm+'_sine'))
 sh=read('sham',25);dr=read('sine',10);xs=[];cases=[]
 assert np.array_equal(sh[:,30:],dr[:,30:])
 assert not dr[:,29].any() and not sh[:,29].any()
 for receiver,donor,ix,tag in [(dr,sh,[5,9,10],'reset'),(sh,dr,[5,9,10],'transfer'),(dr,sh,[10],'network_reset'),(dr,sh,[5,9],'junction_reset')]:
  v=receiver.copy();v[:,ix]=donor[:,ix]
  xs.append(v);cases.extend(dict(**z,intervention=tag) for z in labels)
 launch('fine_swap',np.vstack(xs),np.tile(p,(4,1)),cases,10,us=5,rec=500)
 before=read('sham',15);before[:,31]=0.
 launch('fine_pump0',before,configs,labels,20,drive=10,us=5,rec=500)
 return labels,first
def report(labels,first):
 a=summarize('fine_min_sham');b=summarize('fine_other_sham')
 c=summarize('fine_min_sine');d=summarize('fine_other_sine')
 quiet=np.r_[a['vmax'][first,5:].max(1),b['vmax'][:,5:].max(1)]<0.
 both=lambda left,right:np.r_[left[first],right]
 stim=both(stats(c,0,10000)[0],stats(d,0,10000)[0])
 post=both(stats(c,10000,20000)[0],stats(d,10000,20000)[0])
 late=both(stats(c,10250,20000)[0],stats(d,10250,20000)[0])
 resp=quiet&(stim>0)&(post>=2)
 sw,off=[summarize(s) for s in ['fine_swap','fine_pump0']]
 ctr=stats(sw,0,10000)[0].reshape(4,-1)
 cntd=stats(off,0,10000)[0];cntp=stats(off,10000,20000)[0]
 ok=(sw['flags'].reshape(4,-1)==0).all(0)&(off['flags']==0)
 cols=['during','post','delayed','reset','transfer','network_reset','junction_reset','pump_off_during','pump_off_post']
 vals=np.vstack([stim,post,late,ctr,cntd,cntp]).T
 groups=['minimal','minus3','full']
 old={}
 for arch in groups:
  label='single_controls'+('' if arch=='minimal' else '_'+arch)
  rows=list(csv.DictReader(open('results/'+label+'.csv')))
  old.update({(arch,int(z['key'])):z for z in rows})
 data=[]
 for i,v in enumerate(labels):
  prev=old[v['arch'],v['key']]
  row=dict(**v,control_silent=int(quiet[i]),memory=int(resp[i]),valid_interventions=int(ok[i]))
  for key,vv in zip(cols,vals[i]):
   row[key]=int(vv);row['coarse_'+key]=int(prev[key])
  data.append(row)
 write('results/step_controls.csv',data)
 out={}
 for arch in groups:
  sel=[z for z in data if z['arch']==arch]
  totals=dict(n=len(sel),valid=sum(z['valid_interventions'] for z in sel),respond=sum(z['memory'] for z in sel))
  for col in cols:
   both=[r for r in sel if r['valid_interventions']]
   totals[col]=dict(counts_agree=sum(v[col]==v['coarse_'+col] for v in both),n_at_least_two=sum(v[col]>=2 for v in both),
    criterion_changes=sum((v[col]>=2)!=(v['coarse_'+col]>=2) for v in both))
  out[arch]=totals;print(arch,totals,flush=True)
 dump('results/step_controls.json',out)
if __name__=='__main__':report(*collect())
