from newfigs import *
f=plt.figure(figsize=(6.5,7.24))
m=dict(np.load(D/'map.npz'))
label(f,.002,.994,'A');label(f,.367,.994,'B')
grid=f.add_axes([.065,.764,.196,.196]);grid.set(xlim=(0,5),ylim=(0,5));grid.axis('off')
for i in range(25):
 y,x=divmod(i,5)
 grid.add_patch(Rectangle((x+.035,4-y+.035),.93,.93,facecolor=O if m['fc'][i] else B))
for x,y,c in [(0,4,'D'),(2,2,'F')]:grid.text(x+.5,y+.5,c,ha='center',va='center',fontsize=8.7,color='white',fontweight='bold')
txt(f,.16,.733,'9 firing cells (F)',7.8,O);txt(f,.16,.706,'16 dormant cells (D)',7.8,B)
txt(f,.709,.973,'Isolated cells',8.9)
a=f.add_axes([.451,.723,.522,.213])
t=np.arange(-2000,4001)*.001
phase(a,0,4)
u=dict(np.load(D/'isolation_5.npz'))
# The isolated FC starts with the 15 s resting trajectory, the DC with its 25 s control.
q=dict(np.load(D/'dose_5.npz'))
v=q['isolated_0.1']
fc=np.r_[u['FC'][-2001:-1,0],v[:,0,0]]
dc=np.r_[u['control'][-2001:-1,0],v[:,-1,0]]
a.plot(t,fc,color=O,lw=.86,label='F');a.plot(t,dc,color=B,lw=.88,label='D')
a.set(xlim=(-2,4),ylim=(-85,34),yticks=[-75,-50,-25,0,25],ylabel=r'$V_m$, mV',xlabel='Time, s')
a.legend(loc='upper right',ncol=2);a.text(1.6,17,'0.1 µM ACh',ha='center',fontsize=7.8,fontweight='bold')
export('fig13_B.csv',['time_s','FC_mV','DC_mV'],zip(t,fc,dc))
for j,(tag,title) in enumerate([('normal','SR calcium uptake intact'),('no_pump','SR calcium uptake inhibited in D cells')]):
 x=.087+.494*j;label(f,x-.085,.645,'CD'[j]);txt(f,x+.194,.622,title,8.1)
 ax=f.add_axes([x,.447,.396,.143]);ca=f.add_axes([x,.349,.396,.086])
 ar=np.concatenate([m[tag+'_pre'][-2001:-1],m[tag][:-1],m[tag+'_wash'][:2001]])
 ts=np.arange(-2000,6001)*.001
 for a0 in [ax,ca]:phase(a0,0,4);a0.set(xlim=(-2,6),xticks=[-2,0,2,4,6])
 for i,col in [(12,O),(0,B)]:
  ax.plot(ts,ar[:,i,0],color=col,lw=.68)
  ca.plot(ts,ar[:,i,1],color=col,lw=.78)
 ax.set(ylim=(-94,45),yticks=[-75,-50,-25,0,25],ylabel=r'$V_m$, mV')
 ax.tick_params(labelbottom=False);ax.text(2,31,'0.1 µM ACh',fontsize=7,ha='center',fontweight='bold')
 ca.set(ylim=(-.08,2.3),yticks=[0,1,2],xlabel='Time, s',ylabel='Network SR\nCa, mM');ca.yaxis.label.set_size(7.05);ca.yaxis.labelpad=3
 export('fig13_'+'CD'[j]+'.csv',['time_s','FC_mV','DC_mV','FC_NSR_mM','DC_NSR_mM'],zip(ts,ar[:,12,0],ar[:,0,0],ar[:,12,1],ar[:,0,1]))
label(f,.002,.266,'E');label(f,.496,.266,'F')
txt(f,.289,.248,'Uncoupled at ACh onset',8.3)
txt(f,.779,.248,'Effect of local ACh',8.3)
ax=f.add_axes([.087,.072,.396,.145]);ts=np.arange(4001)*.001
phase(ax,0,4)
for i,c in [(12,O),(0,B)]:ax.plot(ts,m['disconnected'][:,i,0],color=c,lw=.76)
ax.set(xlim=(0,4),xticks=np.arange(5),ylim=(-90,35),yticks=[-75,-50,-25,0,25],ylabel=r'$V_m$, mV',xlabel='Time after ACh onset, s')
export('fig13_E.csv',['time_s','FC_mV','DC_mV'],zip(ts,m['disconnected'][:,12,0],m['disconnected'][:,0,0]))
ax=f.add_axes([.581,.072,.396,.145]);ax.set(xlim=(-.5,3.5),xticks=range(4),xticklabels=['0','0.1','0.2','10'],ylabel='APs per cell',ylim=(0,15),yticks=[0,5,10,15],xlabel='ACh, µM')
tab=readcsv(D/'dose_5.csv')
for i,(name,lab,c) in enumerate([('control','Coupled',NAVY),('restored','SR restored',GREEN),('isolated','Isolated',GRAY)]):
 vals=[int(next(s['FC_min'] for s in tab if s['arm']==name and float(s['ach'])==u)) for u in [0,.1,.2,10]]
 ax.bar(np.arange(4)+(i-1)*.26,vals,.235,color=c,label=lab)
 for u,vv in enumerate(vals):
  if vv==0:ax.plot([u+(i-1)*.26],[.25],'o',ms=2.6,color=c)
ax.legend(fontsize=6.35,ncol=3,loc='lower center',bbox_to_anchor=(.5,1.012),handlelength=.85,columnspacing=.75,borderaxespad=0)
for a in list(f.axes):
 x0,y0,ww,hh=a.get_position().bounds
 a.set_position([x0,.181+.819*y0,ww,.819*hh])
for t in list(f.texts):
 xc,yc=t.get_position();t.set_position([xc,.181+.819*yc])
label(f,.002,.179,'G')
a=f.add_axes([.116,.057,.848,.105]);phase(a,0,4)
for label1,col in [('baseline',GRAY),('ACh',GREEN)]:
 rr=[r for r in readcsv(D/'fig13_junctions.csv') if r['phase']==label1]
 t=np.array([float(v['central_crossing_ms_from_ACh'])/1000 for v in rr])
 i=np.array([float(v['mean_pA_inward_per_junction_150_to_50_ms_before_crossing']) for v in rr])
 a.plot(t,i,'o-',color=col,lw=.8,ms=3.3)
a.set(xlim=(-5,4),xticks=np.arange(-5,5),ylim=(0,2.6),yticks=[0,1,2],xlabel='Time from ACh application, s',ylabel='Inward current\nper junction, pA')
a.yaxis.label.set_size(7.6)
a.text(-2.55,1.7,'D to F during diastole',va='center',ha='center',fontsize=8,fontweight='bold')
emit(f,'Figure_13')
