"""Common-pool figure. All panels use the 0.01 ms GPU integration and the fixed selection rule."""
from house import *
from matplotlib.ticker import FuncFormatter
def draw(stem='Figure_10'):
 data=np.load('results/example.npz'); t=data['t']; cm=data['cm'];v=data['V'];cal=data['Ca']
 events=jsonread('checks/representative_crossings.json')
 q=jsonread('results/single_controls.json')
 z=q['groups']['all'];n=z['n'];peak=events['sine']['times'][-1]
 fig=plt.figure(figsize=(6.5,5.25))
 for j,k in enumerate((1,2)):
  left=.102+.488*j;wid=.391
  label(fig,.007+.489*j,.993,'AB'[j])
  txt(fig,left+wid/2,.970,['SR Ca pumping intact','SR Ca pumping inhibited'][j],9.1)
  for h,(bottom,height,units) in enumerate([(.744,.175,r'$V_{m}$, mV'),(.598,.123,'Network SR\nCa, mM'),(.452,.116,'External\ncurrent, pA')]):
   ax=fig.add_axes([left,bottom,wid,height])
   phase(ax,10,20,None if j else peak)
   ax.set(xlim=(0,30),xticks=np.arange(0,31,5))
   ax.set_ylabel(units,fontsize=7.45,labelpad=1.9)
   ax.tick_params(axis='both',labelsize=6.9)
   if h==0:
    ax.plot(t,v[k],color=BLUE,lw=.68)
    ax.set(ylim=(-107,47),yticks=[-100,-50,0,40])
   if h==1:
    ax.plot(cm,cal[k,:,0],color=GREEN,lw=.86)
    ax.set(ylim=(-.03,1.65),yticks=[0,.5,1.,1.5])
   if h==2:
    ax.plot(t,data['stim'],color=RED,lw=.6)
    ax.set(ylim=(-25,25),yticks=[-20,0,20])
    ax.set_xlabel('Time, s',fontsize=8)
    ax.text(.165,.76,'4 Hz',fontsize=7.2,fontweight='bold',ha='center',va='center',transform=ax.transAxes)
   else:ax.tick_params(labelbottom=False)
  txt(fig,left+wid*15/30,.934,'Sine wave',7.5)
  txt(fig,left+wid*24.25/30,.934,'No memory' if j else 'Memory',7.5,RED)
 label(fig,.007,.366,'C');label(fig,.505,.366,'D')
 txt(fig,.285,.346,'SR state at stimulus cessation',8.55)
 ax=fig.add_axes([.102,.094,.386,.203])
 after=t>=20
 ax.plot(t[after]-20,v[1,after],color=BLUE,lw=.74,label='Unchanged')
 ax.plot(t[after]-20,v[3,after],color=RED,lw=.90,label='Replaced')
 ax.set(xlim=(0,10),xticks=range(0,11,2),yticks=[-80,-40,0,40],ylim=(-96,45),ylabel=r'$V_{m}$, mV',xlabel='Time after stimulation, s')
 ax.tick_params(labelsize=7)
 ax.legend(ncol=2,loc='lower center',bbox_to_anchor=(.5,.985),handlelength=1.3,handletextpad=.35,columnspacing=.85,fontsize=6.9)
 ax=fig.add_axes([.609,.117,.376,.180])
 txt(fig,.790,.342,'Models with ≥2 APs',8.55)
 vals=[n-z['lost_network'],n-z['lost_junction'],n-z['lost_reset'],z['induced_transfer']]
 ax.bar(np.arange(4),np.array(vals),width=.66,color=[B,B,B,O],zorder=3)
 ax.set(xlim=(-.55,3.55),ylim=(0,220),yticks=[0,50,100,150,200],xticks=[0,1,2,3])
 for i,r in enumerate(vals):ax.text(i,r+5,str(r),ha='center',va='bottom',fontsize=7.5,fontweight='bold')
 ax.set_xticklabels(['Network\nSR','Junctional\nSR','Both','Both'],fontsize=6.7)
 ax.set_ylabel('No. of models',fontsize=7.5,labelpad=2)
 ax.grid(axis='x',visible=False)
 ax.text(.97,.98,'n = '+str(n),transform=ax.transAxes,ha='right',va='top',fontsize=7.5)
 ax.plot([-.37,2.39],[-.34,-.34],color=black,clip_on=False,lw=.57,transform=ax.get_xaxis_transform())
 ax.plot([2.61,3.39],[-.34,-.34],color=black,clip_on=False,lw=.57,transform=ax.get_xaxis_transform())
 for x,s in [(1.,'Reset'),(3.,'Transfer')]:
  ax.text(x,-.4,s,transform=ax.get_xaxis_transform(),clip_on=False,ha='center',va='top',fontsize=7.2,fontweight='bold')
 ax.tick_params(axis='y',labelsize=7)
 # Extend the original layout by one row without changing any text or axis sizes.
 h=7.30;scale=5.25/h
 fig.set_size_inches(6.5,h)
 for ax in list(fig.axes):
  x,y,w,vh=ax.get_position().bounds
  ax.set_position([x,1.-scale+scale*y,w,vh*scale])
 for z in list(fig.texts):
  x,y=z.get_position();z.set_position((x,1.-scale+scale*y))
 vol=readcsv('results/volume_example.csv')
 y=np.loadtxt('results/volume_example_vm.csv.gz',delimiter=',',skiprows=1)
 c=np.loadtxt('results/volume_example_ca.csv',delimiter=',',skiprows=1)
 for j,k in enumerate([0,5]):
  left=.102+.488*j;wid=.391
  label(fig,.007+.489*j,.282,'EF'[j])
  txt(fig,left+wid/2,.265,['Network SR volume × 0.5','Network SR volume × 2'][j],8.85)
  end=20.+float(vol[k]['last_ms'])*.001
  for m,(bt,ht) in enumerate([(.135,.105),(.057,.065)]):
   ax=fig.add_axes([left,bt,wid,ht]);phase(ax,10,20,end)
   ax.set(xlim=(0,30),xticks=np.arange(0,31,5))
   ax.tick_params(axis='both',labelsize=6.85)
   if m==0:
    ax.plot(y[:,0],y[:,1+k],color=BLUE,lw=.62)
    ax.set(ylim=(-111,45),yticks=[-100,-50,0,40])
    ax.set_ylabel(r'$V_{m}$, mV',fontsize=7.45,labelpad=1.9)
    ax.tick_params(labelbottom=False)
   else:
    ax.plot(c[:,0],c[:,1+k],color=GREEN,lw=.76)
    ax.set(ylim=(-.03,1.65),yticks=[0,.5,1.,1.5])
    ax.set_ylabel('Network SR\nCa, mM',fontsize=7.25,labelpad=1.75)
    ax.set_xlabel('Time, s',fontsize=8.)
 emit(fig,stem)
if __name__=='__main__':draw()
