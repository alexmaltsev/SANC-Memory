"""Step-size check. Same protocol with smaller numerical steps for the full
responder set plus cases that were excluded for numerical reasons at the primary step.
Original denominators do not change. An extra matched validation is never substituted."""
from screen_analysis import *
def run(arch):
 label={'minimal':'min','minus3':'minus3','full':'full'}[arch]
 g='grid_'+arch;d='sine_'+arch
 c=np.load(path(d)/'class.npz')
 bad=np.where(invalid(g)!=0)[0]
 tags={int(k):'base_excluded' for k in bad}
 tags.update({int(k):'drive_excluded' for k in c['keys'][~c['valid']]})
 tags.update({int(k):'primary' for k in c['keys'][c['main']]})
 ids=np.array(sorted(tags.keys()))
 if not len(ids):print('No validation points',arch);return
 inp=readx(g,'input')[ids];par=readp(g)[ids]
 labels=[dict(key=i,group=tags[i]) for i in ids]
 ref='fine_'+label
 launch(ref+'_sham',inp,par,labels,35,us=5,rec=500)
 match=invalid(ref+'_sham')==0
 pr=readp(ref+'_sham')[match];pr[:,10]=20.;pr[:,11]=4.
 launch(ref+'_sine',readx(ref+'_sham',15)[match],pr,[v for v,w in zip(labels,match) if w],20,drive=10,us=5,rec=500)
 a=summarize(ref+'_sham');b=summarize(ref+'_sine')
 ok=b['flags']==0
 silent=a['vmax'][match,5:].max(1)<0
 driven=stats(b,0,10000)[0];post=stats(b,10000,20000)[0]
 guard=stats(b,10250,20000)[0];first=stats(b,10000,20000)[3]
 late=stats(b,18000,20000)[0];delayed=stats(b,11000,20000)[0]
 response=(post>=2)&(driven>=1)&silent&ok
 strong=response&(guard>=2)&(driven>=20)
 transient=strong&(late==0)&(delayed>0)
 coarse={i:int(n) for i,n in zip(c['keys'],c['post'])}
 group=np.array([tags[i] for i in ids])[match]
 print(arch,[(g1,sum(group==g1),sum((group==g1)&ok),sum((group==g1)&response)) for g1 in np.unique(group)],flush=True)
 out=[]
 for i,key in enumerate(ids[match]):
  out.append(dict(key=key,group=tags[key],valid=int(ok[i]),silent=int(silent[i]),drive=driven[i],post=post[i],post_coarse=coarse.get(key,None),delayed250=guard[i],response=int(response[i]),robust=int(strong[i]),transient=int(transient[i]),first_post_ms=first[i]))
 write(f'results/fine_{label}.csv',out)
 dump(f'checks/fine_{label}.json',dict(n=len(ids),n_valid_pre=int(match.sum()),n_valid=int(ok.sum()),
    coarse_positive=sum(v=='primary' for v in tags.values()),repeated=int((response&(group=='primary')).sum()),
    fine_responder_after_exclusion=int((response&(group!='primary')).sum())))
if __name__=='__main__':
 for x in sys.argv[1:]:run(x)
