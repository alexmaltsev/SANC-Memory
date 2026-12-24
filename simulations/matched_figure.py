"""Use the common eligible full-grid cohorts in A/B and the fixed sample of 219 positive settings in C-F."""
from house import *
def draw():
 rows=readcsv('results/matched_summary.csv')
 options=[('V',[.5,.75,1.,1.25,1.5,2.],r'Fixed $P_{up}$','Network SR volume, %'),
          ('Vfixed',[.5,.75,1.,1.25,1.5,2.],r'Fixed total uptake capacity','Network SR volume, %'),
          ('paired',[],r'Doubling network SR volume',''),
          ('gCaL',[.8,.9,1.,1.1,1.2],r'L-type Ca current',r'$g_{CaL}$, %'),
          ('If',[0.,.25,.5,1.,2.],r'Funny current',r'$g_{f}$, % of full model'),
          ('IbNa',[0.,.25,.5,1.,2.],r'Background Na current',r'$g_{bNa}$, % of full model')]
 d={z['arm']:z for z in rows}
 assert int(d['reference']['memory'])==219 and len(rows)==28
 f=plt.figure(figsize=(6.5,6.4))
 for i,(tag,values,ti,xx) in enumerate(options):
  level=0. if tag in ('If','IbNa') else 1.
  selected=[d['reference'] if a==level else d[tag+f'{a:g}'] for a in values]
  x=np.array(values)*100
  ids=[50,75,100,125,150,200] if i<2 else [80,90,100,110,120] if i in [2,3] else [0,25,50,100,150,200]
  b=[.736,.436,.134][i//2];l=.091 if i%2==0 else .592
  ax=f.add_axes([l,b,.380,.207])
  label(f,l-.085,b+.251,'ABCDEF'[i])
  if i<2:
   common=[q for q in readcsv('results/volume_common.csv') if q['strategy']==tag and q['control_below_mV']=='0']
   assert len(common)==3 and len(set(v['n'] for v in common))==1
   n=int(common[0]['n'])
   counts=np.array([int(q['memory']) for q in common])
   xx1=np.array([0,1,2])
   vals=100.*counts/n
   ax.bar(xx1,vals,color=B,width=.55,zorder=3)
   for a,b,numb in zip(xx1,vals,counts):ax.text(a,b+.45,f'{numb:,}',ha='center',va='bottom',size=7.9,weight='bold')
   ax.set(xlim=(-.55,2.55),xticks=xx1,xticklabels=['50','100','200'],xlabel=xx,ylim=(0,26.),yticks=[0,5,10,15,20,25],ylabel='Models with memory, %')
   ax.yaxis.label.set_size(7.7)
   ax.set_title(ti,pad=2.8,fontsize=8.8)
   ax.text(.04,.94,f'n = {n:,}',ha='left',va='top',transform=ax.transAxes,fontsize=7.8)
   ax.grid(axis='x',visible=False)
   continue
  if tag=='paired':
   raw=readcsv('results/matched_raw.csv')
   ref={q['key']:int(q['post_APs']) for q in raw if q['arm']=='reference'}
   for j,key in enumerate(('V2','Vfixed2')):
    dif=np.array([int(q['post_APs'])-ref[q['key']] for q in raw if q['arm']==key and int(q['elicited'])])
    # Centered stacks for identical integer AP differences. No random jitter.
    assert len(dif)==[63,120][j]
    for val,nobs in zip(*np.unique(dif,return_counts=True)):
     dx=(np.arange(nobs)-(nobs-1)*.5)*min(.063,.53/max(nobs-1,1))
     ax.scatter(j+dx-.059,np.full(nobs,val),s=5.9,marker='o',facecolor=B,lw=.1,edgecolor=B,alpha=.64,zorder=3)
    quant=np.percentile(dif,[25,50,75])
    ax.plot([j+.34,j+.34],quant[::2],lw=1.15,color=RED,zorder=5)
    ax.plot([j+.247,j+.433],quant[[1,1]],lw=1.75,color=RED,zorder=5)
    ax.text(j,38,'n = '+str(len(dif)),va='bottom',ha='center',fontsize=7.1)
   ax.axhline(0,ls='--',lw=.72,color=GRAY)
   ax.set(xlim=(-.5,1.5),ylim=(-4,45),xticks=[0,1],xticklabels=[r'Fixed $P_{up}$','Fixed total uptake'],yticks=[0,10,20,30,40],ylabel='Change in AP count')
   ax.grid(axis='x',visible=False)
   ax.yaxis.label.set_size(7.65)
   ax.set_title(ti,pad=2.8,fontsize=8.8)
   continue
  for key,color,sym,ms,sty,name in [('stim_eligible',O,'o',5.75,'--','Dormant and activated'),('memory',BLUE,'o',3.2,'-','Memory')]:
   y=[int(v[key]) for v in selected]
   assert all(int(v['valid'])>=int(v['quiet'])>=int(v['stim_eligible'])>=int(v['memory']) for v in selected)
   ax.plot(x,y,color=color,marker=sym,ms=ms,lw=.88,mfc='none' if key!='memory' else color,mew=.77,ls=sty,label=name)
  ax.set(xlim=(x[0]-.05*np.ptp(x),x[-1]+.05*np.ptp(x)),xticks=ids,ylim=(-9,235),yticks=[0,50,100,150,200],xlabel=xx,ylabel='No. of model cells')
  ax.yaxis.label.set_size(7.7)
  ax.set_title(ti,pad=2.8,fontsize=8.8)
  if i==3:f.legend(*ax.get_legend_handles_labels(),loc='lower center',ncols=2,bbox_to_anchor=(.540,.012),fontsize=7.85,handletextpad=.38,columnspacing=1.4)
 txt(f,.333,.031,'D–F',7.85)
 emit(f,'Uptake_and_currents')
if __name__=='__main__':draw()
