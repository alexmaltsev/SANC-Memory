from graphics import *
import sys
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
D=ROOT/'results'
def export(name,header,rows):
 with open(D/name,'w',newline='') as f:
  wr=csv.writer(f);wr.writerow(header);wr.writerows(rows)
def f7():
 f=plt.figure(figsize=(6.5,6.12))
 rows=[]
 for j,(k,title) in enumerate([('full','Full model'),('minus3','Three currents omitted'),('minimal','Four-component model')]):
  src=readcsv(ROOT.parent / 'results' / f'screen_{k}.csv')
  assert len(src)==10000
  counts=np.zeros((2,10,10),int)
  for r in src:
   x=int(r['key'])//1000;y=int(r['key'])%10
   if r['eligible']=='1' and r['excluded']=='0' and float(r['stim_AP'])>0:counts[0,y,x]+=1
   if r['response']=='1':counts[1,y,x]+=1
  assert (counts[0]>=counts[1]).all()
  for x in range(10):
   for y in range(10):rows.append([k,20*(x+1),20*(y+1),*counts[:,y,x]])
  x=.083+.309*j
  txt(f,x+.128,.886,title,8.3)
  for i,y in enumerate([.575,.075]):
   a=f.add_axes([x,y,.255,.270])
   cap=[100,30][i]
   cm=LinearSegmentedColormap.from_list('scale',['#ffffff','#cce0f4','#5b9bca','#104270'] if not i else ['#ffffff','#b7e2c5','#4daf79','#00532e'])
   im=a.imshow(counts[i],origin='lower',vmin=0,vmax=cap,cmap=cm,interpolation='none',aspect='auto')
   for v in np.arange(-.5,10,1):
    a.axhline(v,c='#bfc7ce',lw=.38);a.axvline(v,c='#bfc7ce',lw=.38)
   for iy,ix in zip(*np.nonzero(counts[i])):
    val=counts[i,iy,ix];a.text(ix,iy,str(val),fontsize=5.75,va='center',ha='center',color='white' if val>cap*.62 else '#071c30')
   a.grid(False);ticks=[0,2,4,6,9];labs=['20','60','100','140','200']
   a.set(xticks=ticks,yticks=ticks,xticklabels=labs,yticklabels=labs)
   a.tick_params(labelsize=6.7)
   if j==0:a.set_ylabel(r'$P_{up}$, %',labelpad=1.8)
   a.set_xlabel(r'$g_{CaL}$, %',labelpad=2.2)
   if j==0:

    txt(f,.07,y+.393,['Dormant cells firing during stimulation','Cells exhibiting post-stimulus memory'][i],8.7,align='left')
    cb=f.colorbar(im,cax=f.add_axes([.71,y+.391,.24,.015]),orientation='horizontal',ticks=[0,50,100] if i==0 else [0,15,30]);cb.ax.tick_params(labelsize=6.6,length=1.7,pad=1);cb.outline.set_linewidth(.4)
   txt(f,x+.129,y+.289,f'n = {counts[i].sum():,}',7.8)
   if i==1:txt(f,x+.128,y+.311,title,8.3)
   label(f,x-.046,y+.304,'ABCDEF'[i*3+j],10)
 export('fig7_counts.csv',['variant','gCaL_percent','Pup_percent','dormant_activated','memory'],rows)
 emit(f,'Figure_7')
def f9():
 f=plt.figure(figsize=(6.5,7.28))
 titles=['Reduced $g_{CaL}$, four-component model','5 pA, full model','10 pA, full model']
 for j,(k,mode,cut) in enumerate([(3355,0,10),(3876,5,2.6),(2575,10,2.6)]):
  x=dict(np.load(D/f'extended_{k}_{mode}_1_3_200.npz'))
  y=.704-.305*j
  long=np.concatenate([x['pre'][-5001:-1],x['lower'][:-1],x['drive'][:-1],x['post'][:10001]])
  tt=np.arange(len(long))/1000
  label(f,.002,y+.271,'ABC'[j])
  txt(f,.34,y+.258,titles[j],8.8)
  txt(f,.86,y+.258,'Post-stimulus firing',8.4)
  start=f.add_axes([.087,y+.083,.538,.133]);ca=f.add_axes([.087,y,.538,.072]);cmp=f.add_axes([.737,y,.243,.216])
  for a in (start,ca):
   a.axvline(5,c=GRAY,ls='--',lw=.72);phase(a,35,45)
   a.set(xlim=(0,55),xticks=[0,5,15,25,35,45,55]);a.tick_params(labelsize=7.1,pad=1.8)
  start.plot(tt,long[:,0],color=BLUE,lw=.53)
  start.set(ylim=(-120,43),yticks=[-100,-50,0,40],ylabel=r'$V_m$, mV');start.tick_params(labelbottom=False)
  ca.plot(tt[::3],long[::3,1],color=GREEN,lw=.72)
  ca.set(ylim=(0,2.48),yticks=[0,1,2],ylabel='Network SR\nCa, mM');ca.yaxis.label.set_size(7.1);ca.yaxis.labelpad=5
  cmp.plot(np.arange(10001)*.001,x['post'][:10001,0],color=BLUE,lw=.7,label='Unchanged')
  cmp.plot(np.arange(10001)*.001,x['reset_nsr'][:,0],color=RED,lw=.73,label='Restored')
  cmp.set(ylim=(-110,42),yticks=[-100,-50,0,40],xlim=(0,cut),xticks=[0,2,4,6,8,10] if cut==10 else [0,.5,1,1.5,2,2.5],ylabel=r'$V_m$, mV')
  cmp.tick_params(labelsize=6.7,pad=1.6)
  txt(f,.48,y+.232,'3 Hz',7.1)
  start.annotate(r'$g_{CaL}$ decrease' if j==0 else 'Hyperpolarizing current',xy=(5,1),xycoords=('data','axes fraction'),xytext=(12,7),textcoords='offset points',ha='left',va='center',fontsize=7.1,fontweight='bold',arrowprops=dict(arrowstyle='-|>',color='black',lw=.9,shrinkA=1,shrinkB=0,mutation_scale=8),annotation_clip=False)
  if j==2:ca.set_xlabel('Time, s');cmp.set_xlabel('Time after stimulation, s',fontsize=7.7)
  if j==0:cmp.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,columnspacing=.8,fontsize=6.8,borderaxespad=0)
  export(f'fig9_{"ABC"[j]}.csv',['s','Vm_mV','CaNSR_mM','Vm_after_restoration_mV'],([tt[i],v[0],v[1],x['reset_nsr'][i-45000,0] if i>=45000 else ''] for i,v in enumerate(long)))
 for a in list(f.axes):
  x0,y0,ww,hh=a.get_position().bounds
  a.set_position([x0,.225+.775*y0,ww,.775*hh])
 for t in list(f.texts):
  xc,yc=t.get_position();t.set_position([xc,.225+.775*yc])
 for j,bias in enumerate([5,10]):
  left=.087+.492*j;label(f,left-.084,.218,'DE'[j])
  txt(f,left+.201,.204,str(bias)+' pA during stimulation',8.3)
  a=f.add_axes([left,.052,.397,.115])
  cols=[np.arange(2501)*.001]
  for post,c,l in [(5,BLUE,'5 pA after'),(10,RED,'10 pA after')]:
   q=np.load(D/f'swap_{bias}_{post}.npz')
   cols.append(q['rec'][:2501,0])
   a.plot(cols[0],cols[-1],color=c,lw=.79,label=l)
  a.set(xlim=(0,2.5),ylim=(-85,38),yticks=[-75,-50,-25,0,25],xlabel='Time after stimulation, s',ylabel=r'$V_m$, mV')
  a.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=2,fontsize=6.8,borderaxespad=0)
  export(f'fig9_{"DE"[j]}.csv',['time_s','5pA_mV','10pA_mV'],zip(*cols))
 emit(f,'Figure_9')
def f12():
 f=plt.figure(figsize=(6.5,5.8))
 r=readcsv(ROOT.parent / 'results' / 'volume_grid.csv')
 a={z:{int(q['key']):q for q in r if q['arm']==z and q['activated']=='1' and q['quiet']=='1' and q['drive_valid']=='1' and q['control_valid']=='1'} for z in ['Vfixed0.5','reference','Vfixed2']}
 common=sorted(set.intersection(*[set(v) for v in a.values()]))
 vs=[sum(int(d[i]['response']) for i in common) for d in a.values()]
 assert (len(common),vs)==(5882,[11,119,483]),(len(common),vs)
 sel={r['arm']:r for r in readcsv('matched_summary.csv')}
 gl=['gCaL0.8','gCaL0.9','reference','gCaL1.1','gCaL1.2']
 ax=f.add_axes([.093,.612,.35,.294]);b=f.add_axes([.591,.612,.389,.294])
 label(f,.008,.982,'A');label(f,.516,.982,'B')
 txt(f,.269,.961,'Network SR volume',9);txt(f,.786,.961,'L-type calcium conductance',9)
 ax.bar([0,1,2],vs,color=GREEN,width=.57)
 ax.set(xticks=[0,1,2],xticklabels=['50','100','200'],xlabel='Volume, % of control',ylim=(0,560),ylabel='Cells with memory',yticks=[0,100,200,300,400,500])
 for j,n in enumerate(vs):ax.text(j,n+12,str(n),ha='center',fontsize=8)
 x=np.arange(5);val=[int(sel[s]['stim_eligible']) for s in gl];v2=[int(sel[s]['memory']) for s in gl]
 b.bar(x-.17,val,width=.34,color=B,label='Evoked APs')
 b.bar(x+.17,v2,width=.34,color=GREEN,label='With memory')
 b.set(xticks=x,xticklabels=['80','90','100','110','120'],xlabel=r'$g_{CaL}$, % of control',ylim=(0,287),ylabel='No. of cells',yticks=[0,50,100,150,200,250])
 b.legend(loc='upper center',fontsize=6.9,ncol=2,columnspacing=.7,handlelength=.85)
 for k,vs0 in enumerate([val,v2]):
  for j,n in enumerate(vs0):b.text(j-.19+.38*k,n+6,str(n),ha='center',fontsize=6.45)
 label(f,.008,.472,'C');txt(f,.532,.448,r'Fraction of $I_{CaL}$ conductance assigned to Ca$_v$1.3',9)
 a=readcsv(D/'isoforms.csv')
 for j,(mode,lab,col) in enumerate([(0,r'Reduced $g_{CaL}$',B),(5,'5 pA',GREEN),(10,'10 pA',VIOLET)]):
  h=f.add_axes([.092+.314*j,.126,.259,.246]);h.set_title(lab,fontsize=8.3)
  data=[r for r in a if r['bias']==str(mode)]
  z=np.array([float(r['post']) if int(r['dormant']) and int(r['reference_AP']) else np.nan for r in data])
  h.axvspan(0,45,color='#eeeeee',lw=0);h.text(22,18,'No firing\nbefore the\nintervention',fontsize=6.8,va='center',ha='center',color=GRAY)
  h.plot(np.arange(11)*10,z,'o-',color=col,ms=3.3,lw=1)
  h.set(xticks=np.arange(0,101,20),ylim=(-2,38),yticks=[0,10,20,30],xlim=(-2,102))
  if j==1:h.axvspan(77,83,color='#fbe3d6',lw=0);h.set_xlabel(r'Ca$_v$1.3, %',labelpad=3)
  if j==0:h.set_ylabel('APs in 10 s')
 export('fig12_volume.csv',['percent','eligible_all','memory'],[[u,len(common),v] for u,v in zip([50,100,200],vs)])
 export('fig12_conductance.csv',['percent','eligible','memory'],zip([80,90,100,110,120],val,v2))
 emit(f,'Figure_12')
if __name__=='__main__':
 for n in (sys.argv[1:] or ['7','9','12']):globals()['f'+n]()
