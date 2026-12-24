"""Matched trajectories for the preselected cell. Retain native sampling for figure data."""
from controls import *
def getseries(run,idx):
 v=np.concatenate([z[:,idx].copy() for z in eachsec(run)])
 c=np.concatenate([z[:,:,idx].copy() for z in eachsec(run,'ca')])
 end=readx(run,'end')[idx]
 return np.r_[v,end[0]],np.vstack([c,end[[10,9,12]]])
def extract():
 name,rep,ix=cohort();key=int(readcases(sine)[rep]['key'])
 i=ix.tolist().index(rep)
 assert key==3355
 a=getseries(base,key);b=getseries(sine,rep)
 p=getseries('min_no_pump',i)
 resh=[getseries('min_swap',k*len(ix)+i) for k in range(4)]
 data={}
 for j,q in enumerate(['V','Ca']):
  n=1000 if j==0 else 100
  before=a[j][5*n:15*n]
  ctrl=a[j][5*n:]
  series=np.array([ctrl,np.concatenate((before,b[j])),np.concatenate((before,p[j]))]+[np.concatenate((before,(b[j] if k!=1 else a[j][15*n:])[:10*n],v[j])) for k,v in enumerate(resh)])
  data[q]=series
  assert series.shape[:2]==(7,30*n+1)
  if j==0:
   assert np.allclose(series[[1,3,5,6],20*n],series[1,20*n],atol=.0001)
   assert np.allclose(series[[0,4],20*n],series[0,20*n],atol=.0001)
 t=np.arange(30001)/1000.
 cm=np.arange(3001)/100.
 # Display depolarizing current as positive. The membrane equation subtracts outward current.
 stim=np.where((t>=10)&(t<20),20*np.sin(2*np.pi*4*(t-10)),0.)
 cols=['control','sine','uptake_off','reset_SR','transfer_SR','reset_nsr','reset_jsr']
 np.savetxt('results/example_voltage.csv',np.column_stack([t,stim,data['V'].T]),header='time_s,depolarizing_drive_pA,'+','.join(n+'_mV' for n in cols),delimiter=',',fmt='%.10g',comments='')
 vals=np.column_stack([cm]+[data['Ca'][k] for k in range(7)])
 np.savetxt('results/example_ca.csv',vals,header='time_s,'+','.join(n+'_'+s+'_mM' for n in cols for s in ['nsr','jsr','myoplasm']),delimiter=',',fmt='%.10g',comments='')
 ev={}
 for k,label in enumerate(cols):
  y=data['V'][k]
  a=np.where((y[:-1]<=0)&(y[1:]>0))[0]
  times=t[a]-y[a]/(y[a+1]-y[a])*.001
  counts=np.histogram(times,bins=[0,10,20,30])[0]
  print(label,counts)
  ev[label]=dict(counts=counts.tolist(),times=times.tolist())
 dump('checks/representative_crossings.json',ev)
 np.savez_compressed('results/example.npz',t=t,cm=cm,stim=stim,**data)
if __name__=='__main__':extract()
