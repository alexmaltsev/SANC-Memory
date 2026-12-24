from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator
w=Path(__file__).resolve().parent
import os
v=np.loadtxt(w/'paired_exchange/voltage_key2667.tsv',skiprows=1,delimiter='\t')[:,[3,4,2,1]].T
# Restore the precision of the original 1-ms GPU voltage samples.
v[:,:-1]=v[:,:-1].astype('float32')
w=Path(os.environ.get('SANC_FIGURE_DIR',w/'figures_rebuilt'))
w.mkdir(exist_ok=True,parents=True)
mpl.rcParams.update({'font.family':'Arial','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'axes.labelweight':'bold','axes.axisbelow':True,'xtick.labelsize':8.4,'ytick.labelsize':8.4,'xtick.major.size':2.8,'ytick.major.size':2.8,'mathtext.fontset':'custom','mathtext.rm':'Arial','mathtext.it':'Arial:italic','mathtext.bf':'Arial:bold','path.simplify':False,'pdf.fonttype':42,'svg.fonttype':'none'})
f=plt.figure(figsize=(7.2,3.62),facecolor='white')
for i,x in enumerate([.203,.632]):
 f.text(x+.169,.955,['Original SR state','Exchanged SR state'][i],ha='center',va='center',fontsize=10.8,weight='bold')
for j,y in enumerate([.596,.170]):
 f.text(.005,y+.129,['Stimulated','Unstimulated'][j],ha='left',va='center',fontsize=9.25,weight='bold')
for k,q in enumerate([3,2,0,1]):
 j,i=divmod(k,2);x=[.203,.632][i];y=[.596,.170][j]
 ax=f.add_axes([x,y,.338,.258])
 ax.plot(np.arange(10001)/1000,v[q],lw=.7,color='#002BE0')
 ax.set_ylim(-80,22);ax.set_xlim(0,10)
 ax.set_xticks([0,2,4,6,8,10]);ax.set_yticks([-80,-40,0,20])
 ax.grid(True,color='#D8DCE1',lw=.42)
 if not i:ax.set_ylabel(r'$V_{\mathrm{m}}$, mV',labelpad=1,fontsize=8.7)
 if j:ax.set_xlabel('Time after stimulus cessation, s',labelpad=3,fontsize=8.7)
 f.text(x-.048,y+.283,'ABCD'[k],fontsize=11,weight='bold',va='center',ha='left')
 f.text(x+.003,y+.284,r'Ca$_{\mathrm{NSR}}$ = '+('1.74' if q in (1,3) else '1.04')+' mM',fontsize=8.5,color='#007535',va='center')
 f.text(x+.335,y+.284,['5 APs','0 APs','0 APs','30 APs'][k],fontsize=9.25,weight='bold',va='center',ha='right',color='#0023BD')
f.add_artist(Line2D([.005,.99],[.499,.499],lw=.55,color='#A4AFB9',transform=f.transFigure))
f.savefig(w/'Figure_11.png',dpi=600);f.savefig(w/'Figure_11.tif',dpi=600,pil_kwargs={'compression':'tiff_lzw'});f.savefig(w/'Figure_11.svg',dpi=600)
