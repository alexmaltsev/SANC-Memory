"""Repeat the selective challenges for all positive cases in the matched second and third sweep."""
from screen_analysis import *
def do(arch):
 g='grid_'+arch;d='sine_'+arch
 post='change_'+arch;off='nopump_'+arch
 sel=np.load(path(d)/'class.npz')
 ix=np.flatnonzero(sel['main'])
 if not len(ix):return
 ids=sel['keys'][ix];p=readp(d)[ix];p[:,10]=0
 sham=readx(g,25)[ids];cond=readx(d,10)[ix]
 assert np.array_equal(sham[:,30:],cond[:,30:])
 assert not np.any(sham[:,29]) and not np.any(cond[:,29])
 allstates=[];lab=[]
 for recipient,donor,idx,label in [(cond,sham,[5,9,10],'reset_SR'),(sham,cond,[5,9,10],'transfer_SR'),(cond,sham,[10],'reset_nsr'),(cond,sham,[5,9],'reset_jsr')]:
  a=recipient.copy();a[:,idx]=donor[:,idx];allstates.append(a)
  lab.extend([dict(key=int(k),intervention=label) for k in ids])
 launch(post,np.vstack(allstates),np.tile(p,(4,1)),lab,10)
 x=readx(d,'input')[ix];x[:,31]=0.
 launch(off,x,readp(d)[ix],[dict(key=int(k),intervention='uptake_zero_at_start') for k in ids],20,drive=10)
 m=summarize(post);v=summarize(off)
 freq=stats(m,0.,10000.)[0].reshape(4,-1)
 after=stats(m,250.,10000.)[0].reshape(4,-1)
 valid=(m['flags'].reshape(4,-1)==0).all(0)&(v['flags']==0)
 count0=stats(v,0,10000.)[0];count1=stats(v,10000.,20000.)[0]
 rows=[]
 for i,j in enumerate(ix):
  rows.append(dict(key=int(ids[i]),eligible=int(valid[i]),swap_valid=int((m['flags'].reshape(4,-1)[:,i]==0).all()),pump_valid=int(v['flags'][i]==0),
   pre_nsr=sel['ns0'][j],sham_nsr=sel['nsctl'][j],sine_nsr=sel['nsd'][j],during=sel['stim'][j],post=sel['post'][j],delayed=sel['delay'][j],
   reset=freq[0,i],transfer=freq[1,i],network_reset=freq[2,i],junction_reset=freq[3,i],delayed_reset=after[0,i],delayed_transfer=after[1,i],
   pump_off_during=count0[i],pump_off_post=count1[i]))
 write('results/single_controls_'+arch+'.csv',rows)
 out=dict(total=len(ix),valid=valid.sum(),nsr_gain=(valid&(cond[:,10]>sham[:,10])).sum(),
   lost_reset=(valid&(freq[0]<2)).sum(),lost_network=(valid&(freq[2]<2)).sum(),lost_junction=(valid&(freq[3]<2)).sum(),transfer=(valid&(freq[1]>=2)).sum(),
   pump_captured=(valid&(count0>0)).sum(),lost_pump=(valid&(count0>0)&(count1<2)).sum())
 dump('results/single_controls_'+arch+'.json',out);print(arch,out)
if __name__=='__main__':
 for a in sys.argv[1:]:do(a)
