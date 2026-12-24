"""Additional endpoint checks, all performed on the pre-existing grid. Denominator is fixed."""
from screen_analysis import *
groups=('minimal','minus3','full')
def endpoint(arch):
 a=summarize('grid_'+arch);b=summarize('sine_'+arch)
 z=np.load(path('sine_'+arch)/'class.npz')
 i=np.where(z['main'])[0];keys=z['keys'][i]
 s=readx('sine_'+arch,'input')[i]
 dr=stats(b,0.,10000.)
 after=stats(b,10000.,20000.)
 late=stats(b,10250.,20000.)
 after1=stats(b,11000.,20000.)
 tail=stats(b,18000.,20000.)
 cycles=np.bincount(b['ids'][b['tm']<10000]*40+np.floor(b['tm'][b['tm']<10000]/250).astype(int),minlength=len(z['main'])*40).reshape(-1,40)
 assert np.array_equal(cycles.sum(1),dr[0])
 raw=[]
 for j,k in enumerate(i):
  signal=a['vmax'][keys[j],5:].max()
  r=dict(arch=arch,key=keys[j],drive=dr[0][k],one_AP_each_cycle=int((cycles[k]==1).all()),post=after[0][k],post_after250=late[0][k],after1s=after1[0][k],last2s=tail[0][k],first_post_ms=after[3][k],last_post_ms=after[4][k],
   interval_at_offset_ms=10000+after[3][k]-dr[4][k],pre_voltage=s[j,0],control_peak_mV=signal,stim_min_mV=b['vmin'][k,:10].min(),stim_max_mV=b['vmax'][k,:10].max(),rec_min_mV=b['vmin'][k,10:].min(),rec_max_mV=b['vmax'][k,10:].max(),
   responder_minus10=int(signal<-10 and (b['counts'][k,:10,1].sum()>=1) and (b['counts'][k,10:,1].sum()>=2)),
   responder_minus20=int(signal<-20 and (b['counts'][k,:10,2].sum()>=1) and (b['counts'][k,10:,2].sum()>=2)),
   late_response=int(after1[0][k]>=2),late_and_quiet_control=int(after1[0][k]>=2 and signal<-30),reference_ok=int(z['parent_ok'][k]),
   transient=int(z['central'][k]),transient_reference=int(z['strict'][k]))
  raw.append(r)
 out=dict(arch=arch,n=len(raw))
 for key in ['one_AP_each_cycle','responder_minus10','responder_minus20','late_response','late_and_quiet_control','reference_ok','transient','transient_reference']:
  out[key]=sum(r[key] for r in raw)
 out['delayed_250']=sum(r['post_after250']>=2 for r in raw)
 out['APs_every_cycle_delayed250']=sum(r['one_AP_each_cycle'] and r['post_after250']>=2 for r in raw)
 out['median_pre_Vm_mV']=np.median([v['pre_voltage'] for v in raw])
 out['median_offset_interval_ms']=np.median([v['interval_at_offset_ms'] for v in raw])
 out['min_offset_interval_ms']=np.min([v['interval_at_offset_ms'] for v in raw])
 return raw,out
def check():
 raw=[];out=[]
 for x in groups:
  arr,total=endpoint(x);raw+=arr;out.append(total);print(total)
 write('results/endpoint_checks.csv',raw);dump('results/endpoint_checks.json',out)
if __name__=='__main__':check()
