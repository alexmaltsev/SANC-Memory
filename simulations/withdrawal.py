"""Explicit switch from spontaneous firing to lower gCaL. CPU, adaptive, no stimulus noise.
The sample is a response-conditioned sensitivity check. See analysis/followup.md.
"""
from independent import *
from concurrent.futures import ProcessPoolExecutor
from time import monotonic
groups=['minimal','minus3','full']
examples={'minimal':3355,'minus3':3089,'full':2667}
def cases():
 records=[]
 for arch in groups:
  table=list(csv.DictReader(open('results/screen_'+arch+'.csv')))
  for r in table:
   if r['parent_ok']=='1' and r['response']=='1':
    records.append(dict(arch=arch,key=int(r['key']),gCaL=float(r['gCaL']),Pup=float(r['Pup']),kr=float(r['Kr_ratio']),ncx=float(r['NCX_ratio']),grid_stim=int(r['stim_AP']),grid_post=int(r['post_AP']),grid_transient=int(r['transient']),grid_parent_rate=float(r['parent_rate'])))
 assert [sum(z['arch']==a for z in records) for a in groups]==[66,2,61]
 records.sort(key=lambda r:(examples[r['arch']]!=r['key'],groups.index(r['arch']),r['key']))
 return records
def verify(y):
 assert (np.abs(y[:,25:29].sum(1)-1).max()<1.e-6 and y[:,0].min()>-160. and y[:,0].max()<100.)
 return y
def terminal(pre,interval=10):
 a=pre[-interval*2000-1:]
 tm=events(a)
 rate=1000/np.mean(np.diff(tm)) if len(tm)>1 else 0
 cv=np.std(np.diff(tm))/np.mean(np.diff(tm)) if len(tm)>1 else np.nan
 return dict(ref_n=len(tm),ref_Hz=rate,ref_CV=cv,ref_min=a[:,0].min(),ref_max=a[:,0].max(),parent_regular=int(len(tm)>=15 and 1.5<=rate<=4.5 and cv<.1 and a[:,0].min()<-40 and a[:,0].max()>0))
def count(y):return len(events(y))
def stimulated(before,c,sham,hz,amp,regular,quiet,quiet40,primary=True):
 drive=verify(run(before,c,amp=amp,rate=hz))
 after=verify(run(drive[-1],c,40000 if primary else 10000))
 ts=np.array(events(drive))
 rec=np.array(events(after))
 post=int((rec<10000).sum())
 activated=bool(len(ts))
 delay=int(((rec>=250.)&(rec<10000)).sum())
 h=bool(quiet and regular and activated and post>=2)
 cycles=np.bincount(np.floor(ts*hz*.001).astype(int),minlength=10*hz)
 each=int(len(cycles)==10*hz and np.all(cycles==1))
 val=dict(Hz=hz,peak=amp,valid=1,driven_AP=len(ts),each_cycle=each,post_AP=post,post_after250ms=delay,
  last_AP_ms=rec[rec<10000][-1] if post else None,respond=int(h),delayed_response=int(h and delay>=2),stim_CaNSR=drive[-1,10],min_stim_Vm=drive[:,0].min(),max_stim_Vm=drive[:,0].max())
 output=dict(drive=drive,post=after)
 if primary:
  val.update(extra_AP_10_40=int((rec>=10000.).sum()),last10s_AP=int((rec>=30000.).sum()),quiet_end=int(h and quiet40 and (rec>=30000.).sum()==0))
  donor=drive[-1].copy();donor[10]=sham[20000,10]
  reset=verify(run(donor,c))
  oc=c.copy();oc[0]=0.
  off=verify(run(before,oc,amp=amp,rate=hz));off_rec=verify(run(off[-1],oc))
  val.update(nsr_reset_AP=count(reset),pump_off_drive=count(off),pump_off_rec=count(off_rec))
  output.update(reset=reset,pump0=off,pump0_post=off_rec)
 return val,output
def simulate(r):
 arch=r['arch'];key=r['key'];save=examples[arch]==key
 init=boot(.464,r['Pup'])[:29].copy()
 pars=knobs(arch,kr=r['kr'],ncx=r['ncx'])
 c=np.ascontiguousarray([r['Pup']*.001,.464,*pars[:9]])
 pre=verify(run(init,c,35000))
 term=terminal(pre)
 regular=term['parent_regular']
 c[1]=r['gCaL']
 lower=verify(run(pre[-1],c,30000))
 branch=lower[-1]
 sham=verify(run(branch,c,50000))
 quiet=bool(lower[-20001:,0].max()<0 and sham[:40001,0].max()<0)
 quiet40=bool(quiet and sham[40000:,0].max()<0)
 base=dict(**r,**term,pre_AP=count(lower[-20001:]),sham_AP=count(sham[:40001]),sham_extended_AP=count(sham[40000:]),baseline_CaNSR=branch[10],sham_CaNSR=sham[20000,10],quiet=int(quiet),quiet40=int(quiet40))
 nearest=min([2,3,4],key=lambda j:abs(j-term['ref_Hz']))
 arms=[('4Hz',4,20.),('near_peak',nearest,20.),('near_charge',nearest,float(5*nearest))]
 res=[];cache={};parts=dict(pre=pre[-20001:],lower=lower,sham=sham)
 for tag,rate,amp in arms:
  if (rate,amp) not in cache:
   try:
    row,data=stimulated(branch,c,sham,rate,amp,regular,quiet,quiet40,tag=='4Hz')
    cache[rate,amp]=row
    if save:parts.update({tag+'_'+k:y for k,y in data.items()})
   except (AssertionError,ValueError,FloatingPointError) as err:
    if tag=='4Hz':raise
    cache[rate,amp]=dict(Hz=rate,peak=amp,valid=0)
  res.append(dict(**base,arm=tag,**cache[rate,amp]))
 if save:
  np.savez_compressed('results/switch_'+arch+'.npz',**{k:a[:,[0,5,9,10,11,12]] for k,a in parts.items()})
 return res
def report(rows):
 groups_out=[]
 for arch in groups:
  for arm in ['4Hz','near_peak','near_charge']:
   base=[r for r in rows if r['arch']==arch and r['arm']==arm]
   if not base:continue
   approved=[r for r in base if r['valid'] and r['parent_regular'] and r['quiet']]
   yes=[r for r in approved if r['respond']]
   desc=dict(arch=arch,arm=arm,n=len(base),valid=sum(r['valid'] for r in base),regular=sum(r['parent_regular'] for r in base),quiet=sum(r['quiet'] for r in base),eligible=len(approved),
    fired=sum(r['driven_AP']>0 for r in approved),memory=len(yes),delayed=sum(r['delayed_response'] for r in yes),each_cycle=sum(r['each_cycle'] for r in approved),each_and_memory=sum(r['each_cycle'] for r in yes))
   if arm=='4Hz':desc.update(no_AP_last10_at40s=sum(r['quiet_end'] for r in yes),lost_nsr=sum(r['nsr_reset_AP']<2 for r in yes),pump_captured=sum(r['pump_off_drive']>0 for r in yes),lost_pump=sum(r['pump_off_drive']>0 and r['pump_off_rec']<2 for r in yes))
   groups_out.append(desc);print(desc,flush=True)
 dump('results/switch_summary.json',groups_out)
def main(test=False,workers=3):
 start=monotonic();tab=cases()
 if test:tab=tab[:3]
 out=[]
 with ProcessPoolExecutor(max_workers=workers) as pool:
  for i,result in enumerate(pool.map(simulate,tab)):
   main=result[0];out.extend(result)
   print(i+1,main['arch'],main['key'],main['quiet'],main['driven_AP'],main['post_AP'],main['pump_off_rec'],main['nsr_reset_AP'],'time',round(monotonic()-start,2),flush=True)
   if (i+1)%10==0:write('checks/switch_running.csv',out)
 write('results/switch_protocol.csv',out)
 report(out)
if __name__=='__main__':main('test' in sys.argv)
