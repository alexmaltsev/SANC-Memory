"""Supplementary traces from duration and store manipulations at a fixed setting."""
from house import *
def make():
 dur=readcsv('results/representative_duration.csv')
 variants=readcsv('results/representative_SR_interpolation.csv')
 load=readcsv('results/representative_imposed_SR.csv')
 def xy(rows,x,y):return np.array([[float(v[x]),float(v[y])] for v in rows]).T
 f=plt.figure(figsize=(6.5,4.95))
 for i,(a,b) in enumerate([(.107,.596),(.600,.596),(.107,.111),(.600,.111)]):
  ax=f.add_axes([a,b,.379,.32])
  label(f,a-.10,b+.38,'ABCD'[i])
  if i<2:
   x,y=xy(dur,'drive_s','CaNSR' if not i else 'post')
   ax.plot(x,y,'o-',color=GREEN if not i else BLUE,ms=3.5)
   ax.set(xlim=(-.3,10.3),xlabel='Stimulus duration, s',xticks=range(0,11,2))
   ax.set_title(['Network SR Ca at stimulus cessation','Post-stimulus APs'][i],fontsize=8.5)
   if i==0:ax.set(ylabel=r'Ca$_{NSR}$, mM',ylim=(.5,1.51),yticks=[.5,.75,1.,1.25,1.5])
   else:ax.set(ylabel='No. of APs',ylim=(-.6,12.3),yticks=range(0,13,3))
  if i==2:
   x,y=xy(load,'imposed_SR_mM','count')
   ax.plot(x,y,'o-',color=B,ms=3.1,lw=.65)
   ax.set(xlim=(0,3.1),xticks=range(4),ylabel='No. of APs',xlabel='Initial SR Ca, mM',ylim=(-.8,max(y)+1.2))
   ax.set_title('SR loading without stimulation',fontsize=8.5)
  if i==3:
   for key,color,mark,lab in [('conditioned',BLUE,'o','Stimulated'),('unstimulated',RED,'^','Unstimulated')]:
    xx,yy=xy([r for r in variants if r['non_SR']==key],'fraction_stimulated_SR','post')
    ax.plot(100*xx,yy,mark+'-',color=color,ms=3.2,label=lab,lw=.7)
   ax.legend(loc='upper left')
   ax.set(xlim=(-4,105),xticks=range(0,101,25),xlabel='Fraction of SR change imposed, %',ylabel='No. of APs',ylim=(-.6,12.3),yticks=range(0,13,3))
   ax.set_title('Same SR state, different histories',fontsize=8.5)
 emit(f,'Stimulus_duration')
if __name__=='__main__':make()
