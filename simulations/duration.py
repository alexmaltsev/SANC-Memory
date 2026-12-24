"""Mechanism of the preselected example, adaptive solver only.
Vary drive duration while keeping the time of offset and stimulus phase fixed.
Explore imposed calcium load after a long unstimulated interval as a separate intervention.
"""
from verify_cell import *
def duration():
 y0=initial[:29].copy();control=segment(y0,25000)
 tab=[]
 for seconds in [0,.5,1,2,3,4,5,6,7,8,9,10]:
  first=control[-1-int(2000*seconds)]
  y=segment(first,int(seconds*1000),20.) if seconds else first[None,:]
  z=segment(y[-1])
  fired=up(z)
  tab.append(dict(key=key,drive_s=seconds,during=len(up(y)),CaNSR=y[-1,10],CajSR=y[-1,9],post=len(fired),late=sum(q>=250 for q in fired),last_ms=fired[-1] if fired else None,peak_vm=z[:,0].max()))
  print(tab[-1],flush=True)
 write('results/representative_duration.csv',tab)
 stim=segment(control[-20001],10000,20.)[-1];sham=control[-1]
 rows=[];swaps=[]
 for k in ['unstimulated','conditioned']:
  for part in np.linspace(0,1,11):
   x=(sham if k=='unstimulated' else stim).copy()
   idx=[5,9,10]
   x[idx]=(1-part)*sham[idx]+part*stim[idx]
   y=segment(x)
   events=up(y);swaps.append(dict(key=key,non_SR=k,fraction_stimulated_SR=round(part,2),CaNSR=x[10],CajSR=x[9],
    fCQ=x[5],post=len(events),delayed=sum(q>=250 for q in events),peak_vm=y[:,0].max(),last_ms=events[-1] if events else None))
 write('results/representative_SR_interpolation.csv',swaps)
 for level in np.arange(1,31)/10.:
  x=sham.copy();x[9]=x[10]=level;x[5]=.534*level/(.445+.534*level)
  y=segment(x);events=up(y)
  rows.append(dict(key=key,imposed_SR_mM=level,count=len(events),delayed=sum(q>=250 for q in events),peak_vm=y[:,0].max(),last_ms=events[-1] if events else None))
 write('results/representative_imposed_SR.csv',rows)
 print('Done.',flush=True)
if __name__=='__main__':duration()
