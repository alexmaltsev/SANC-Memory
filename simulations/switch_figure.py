"""Transition from a spontaneously firing reference to reduced gCaL in the three common-pool models."""
from house import *
def trace(d,tag,c,div=2):
 y=np.concatenate((d['pre'][:-1,c],d['lower'][:-1,c],d['4Hz_drive'][:-1,c],d[tag][:20001,c]))[::div]
 assert len(y)==120000//div+1
 return y
def draw():
 names=['minimal','minus3','full']
 titles=['Four-component model',r'Model without $I_{bNa}$, $I_{bCa}$ and $I_{st}$','Full model']
 f=plt.figure(figsize=(6.5,6.40))
 vals=[]
 for j,arch in enumerate(names):
  low=[.764,.458,.152][j]
  across=.569
  source=Path('results/switch_'+arch+'.npz')
  if source.is_file():
   with np.load(source) as data:
    d=dict(data)
   v=trace(d,'4Hz_post',0);ct=trace(d,'4Hz_post',3);r=trace(d,'4Hz_reset',0)
   t=np.arange(len(v))*.001
  else:
   saved=np.loadtxt('results/switch_plot_data.csv.gz',delimiter=',',skiprows=1)
   t=saved[:,0];v,ct,r=saved[:,1+3*j:4+3*j].T
  vals.extend([v,ct,r])
  events=np.where((v[:-1]<=0)&(v[1:]>0))[0]*.001
  rec=events[events>=50]; n=len(rec)
  capture=((events>=40)&(events<50)).sum()
  label(f,.006,low+.222,'ABC'[j])
  txt(f,.374,low+.203,titles[j],8.85)
  txt(f,.865,low+.203,str(n)+' post-stimulus APs',8.20)

  txt(f,.093+.75*across,low+.181,'4 Hz',7.25)
  ax=f.add_axes([.093,low+.034,across,.134])
  phase(ax,40,50,rec[-1])
  ax.annotate(r'$g_{CaL}$ decrease',xy=(10,1),xycoords=('data','axes fraction'),xytext=(13,6),textcoords='offset points',ha='left',va='center',fontsize=7.2,fontweight='bold',arrowprops=dict(arrowstyle='-|>',color='black',lw=.95,shrinkA=1,shrinkB=0,mutation_scale=8),annotation_clip=False)
  ax.axvline(10,ls='--',color=GRAY,lw=.74)
  ax.plot(t,v,color=BLUE,lw=.55)
  ax.tick_params(labelbottom=False,labelsize=7.25)
  ax.set(xlim=(0,60),ylim=(-110,45),yticks=[-100,-50,0,40],ylabel=r'$V_{m}$, mV',xticks=range(0,61,10))
  ax=f.add_axes([.093,low-.050,across,.067])
  phase(ax,40,50,rec[-1])
  ax.axvline(10,ls='--',color=GRAY,lw=.74)
  ax.plot(t[::5],ct[::5],color=GREEN,lw=.70)
  ax.set(xlim=(0,60),ylim=(0,2.5),yticks=[0,1,2],ylabel='Network SR\nCa, mM',xticks=range(0,61,10))
  ax.yaxis.label.set_size(7.05);ax.yaxis.labelpad=7.
  ax.tick_params(labelsize=7.1)
  if j==2:ax.set_xlabel('Time, s',fontsize=8.4)
  ax=f.add_axes([.749,low-.05,.234,.218])
  ax.plot(t[50000:]-50,v[50000:],color=BLUE,lw=.68,label='Intact')
  ax.plot(t[50000:]-50,r[50000:],color=RED,lw=.77,label='Reset')
  ax.set(xlim=(0,10),xticks=range(0,11,2),ylim=(-110,45),yticks=[-100,-50,0,40],ylabel=r'$V_m$, mV')
  if j>0:ax.set(xlim=(0,2),xticks=np.arange(0,2.1,.5),xticklabels=['0','0.5','1.0','1.5','2.0'])
  ax.yaxis.label.set_size(7.4);ax.yaxis.labelpad=.5
  ax.tick_params(labelsize=7.05)
  if j==2:ax.set_xlabel('Time after stimulus, s',fontsize=7.9)
  if j==1:ax.legend(loc='upper right',fontsize=6.65,handlelength=1.4,labelspacing=.3,handletextpad=.38)
  print(arch,capture,n)
 if source.is_file():np.savetxt('results/switch_plot_data.csv.gz',np.column_stack([t]+vals),comments='',header='time_s,'+','.join(x+'_'+k for x in names for k in ('Vm_mV','CaNSR_mM','network_reset_Vm_mV')),delimiter=',',fmt='%.17g')
 with mpl.rc_context({'path.simplify':True,'path.simplify_threshold':.025}):emit(f,'Figure_8')
if __name__=='__main__':draw()
