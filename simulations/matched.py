"""One-at-a-time mechanistic challenges across the complete, fixed primary responder set.
The unselected 108-point analysis is separate. Do not use this group to infer prevalence."""
from cell_batch import *
from screen_analysis import summarize,stats
from process import write,dump
import csv,sys
def changes():
 # name, x[30] multiplier, x[31] multiplier, overrides
 yield 'reference',1.,1.,{}
 for v in [.50,.75,1.25,1.5,2.]:
  yield f'V{v:g}',1.,1.,dict(volume=v)
  yield f'Vfixed{v:g}',1.,1/v,dict(volume=v)
 for fraction in [.25,.5,1.,2.]:
  yield f'If{fraction:g}',1.,1.,dict(gf=fraction)
  yield f'IbNa{fraction:g}',1.,1.,dict(bna=fraction)
 for f in [.8,.9,1.1,1.2]:
  yield f'gCaL{f:g}',f,1.,{}
 for f in [.8,1.2]:yield f'Pup{f:g}',1.,f,{}
 yield 'IbCa',1.,1.,dict(bca=1.)
 yield 'Ist',1.,1.,dict(st=1.)
 yield 'three',1.,1.,dict(bca=1.,bna=1.,st=1.)
def run():
 a=np.load(path('sine_minimal')/'class.npz')
 fixed=a['keys'][a['main']]
 assert len(fixed)==219
 x=readx('grid_minimal','input')[fixed]
 p=readp('grid_minimal')[fixed]
 lab=[];z=[];w=[]
 for tag,gs,pu,opt in changes():
  b=x.copy();b[:,30]*=gs;b[:,31]*=pu
  q=p.copy()
  for k,fac in opt.items():q[:,pnames.index(k)]=fac
  z.append(b);w.append(q)
  lab.extend(dict(arm=tag,key=key,gs=gs,pump_factor=pu,volume=q[i,8],If=q[i,4],IbNa=q[i,5],IbCa=q[i,6],Ist=q[i,7]) for i,key in enumerate(fixed))
 launch('matched_ref',np.vstack(z),np.vstack(w),lab,35)
 valid=invalid('matched_ref')==0
 u=readx('matched_ref',15)[valid];q=readp('matched_ref')[valid];q[:,10]=20.;q[:,11]=4.
 # Apply the same perturbation to all valid configurations, including those now firing.
 launch('matched_drive',u,q,[l for l,c in zip(lab,valid) if c],20,drive=10)
def summarize_all():
 p='matched_ref';d='matched_drive'
 a=summarize(p);b=summarize(d)
 valid=(a['flags']==0)
 assert np.array_equal(readx(p,15)[valid],readx(d,'input'))
 ids=np.where(valid)[0]
 inv=np.full(len(valid),-1);inv[ids]=np.arange(len(ids))
 prec=stats(a,5000,15000)[0];sham=stats(a,15000,35000)[0]
 dd=stats(b,0,10000)[0];pp=stats(b,10000,20000)[0];late=stats(b,10250,20000)[0]
 p0=readx(p,25);p1=readx(d,10);params=readp(d)
 records=[]
 for i,row in enumerate(readcases(p)):
  k=inv[i];ok=(k>=0 and b['flags'][k]==0)
  quiet=(ok and a['vmax'][i,5:].max()<0)
  stim=(quiet and dd[k]>=1)
  response=(stim and pp[k]>=2)
  w=dict(row);w.update(valid=int(ok),baseline_APs=int(prec[i]),sham_APs=int(sham[i]),eligible=int(quiet),elicited=int(stim),response=int(response),stim_APs=int(dd[k]) if ok else None,
   post_APs=int(pp[k]) if ok else None,delayed_APs=int(late[k]) if ok else None,CaNSR_no_stim=p0[i,10] if ok else None,CaNSR_stim=p1[k,10] if ok else None,
   delta_nsr=p1[k,10]-p0[i,10] if ok else None,delta_free_nsr_amount_fmol=(p1[k,10]-p0[i,10])*.0116*(.001*np.pi*4*4*70.)*params[k,8] if ok else None)
  records.append(w)
 write('results/matched_raw.csv',records)
 ref=records[:219]
 control=np.load(path('sine_minimal')/'class.npz')
 assert np.array_equal([v['post_APs'] for v in ref],control['post'][control['main']])
 out=[]
 for j,(label,gs,pu,opt) in enumerate(changes()):
  sel=records[219*j:219*(j+1)]
  assert all(v['arm']==label and v['key']==w['key'] for v,w in zip(sel,ref))
  yes=[(v,w) for v,w in zip(sel,ref) if v['elicited']]
  dif=[v['post_APs']-w['post_APs'] for v,w in yes]
  row=dict(arm=label,gs=gs,pump_factor=pu,volume=sel[0]['volume'],If=sel[0]['If'],IbNa=sel[0]['IbNa'],valid=sum(v['valid'] for v in sel),quiet=sum(v['eligible'] for v in sel),stim_eligible=len(yes),
   memory=sum(v['response'] for v in sel),more_APs=sum(x>0 for x in dif),fewer_APs=sum(x<0 for x in dif),ties=sum(x==0 for x in dif),
   median_AP_change=np.median(dif) if dif else None,median_delta_free_nsr_amount_fmol=np.median([v['delta_free_nsr_amount_fmol'] for v,w in yes]) if dif else None)
  out.append(row)
  print(label,'/219 valid,quiet,stim eligible,memory,delta_AP',row['valid'],row['quiet'],len(yes),row['memory'],row['median_AP_change'])
 write('results/matched_summary.csv',out)
if __name__=='__main__':
 run();summarize_all()
