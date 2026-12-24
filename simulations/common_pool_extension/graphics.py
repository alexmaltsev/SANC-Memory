"""Static plots in the manuscript's figure conventions, with native vector text."""
import os,json,csv,hashlib
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import MaxNLocator,FormatStrFormatter,MultipleLocator
import numpy as np
from PIL import Image
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
FIG=Path(os.environ.get('SANC_FIGURE_DIR',ROOT.parent/'Revision/Figures' if ROOT.name=='Model_study' else ROOT/'figures_rebuilt'))
FIG.mkdir(exist_ok=True,parents=True)
PRE=ROOT/'checks';PRE.mkdir(exist_ok=True)
families={f.name for f in font_manager.fontManager.ttflist}
sans='Arial' if 'Arial' in families else 'Liberation Sans' if 'Liberation Sans' in families else 'DejaVu Sans'
mpl.rcParams.update({'font.family':sans,'font.size':8.3,'axes.labelsize':8.5,'axes.labelweight':'bold',
 'axes.titleweight':'bold','axes.titlesize':9.,'axes.titlepad':4,'axes.labelpad':2.5,'axes.linewidth':.55,
 'axes.edgecolor':'#242424','axes.axisbelow':True,'axes.spines.top':False,'axes.spines.right':False,
 'axes.unicode_minus':True,'xtick.direction':'out','ytick.direction':'out','xtick.major.width':.52,'ytick.major.width':.52,
 'xtick.major.size':2.5,'ytick.major.size':2.5,'xtick.labelsize':7.2,'ytick.labelsize':7.2,'xtick.major.pad':2.,'ytick.major.pad':2.,
 'grid.color':'#dddddd','grid.alpha':1.,'grid.linewidth':.42,'axes.grid':True,
 'legend.frameon':False,'legend.fontsize':7.1,'legend.borderaxespad':.2,'legend.handlelength':1.8,'legend.handletextpad':.45,
 'lines.linewidth':.85,'svg.fonttype':'none','pdf.fonttype':42,'ps.fonttype':42,'mathtext.fontset':'custom','mathtext.rm':sans,'mathtext.it':sans+':italic','mathtext.bf':sans+':bold','mathtext.default':'regular',
 'path.simplify':False,'savefig.facecolor':'white','figure.facecolor':'white'})
BLUE='#0000ef';GREEN='#008338';RED='#ec260e';B='#1560a9';O='#ed762d';NAVY='#154062';VIOLET='#9d1788'
PEACH='#fbe3d6';PALE='#dcebf7';GRAY='#575757';black='#121212'
def label(f,x,y,ch,size=11.2):f.text(x,y,ch,size=size,fontweight='bold',va='top',ha='left',color='black')
def txt(f,x,y,t,size=8.5,co='black',weight='bold',align='center',va='center',**k):return f.text(x,y,t,va=va,ha=align,color=co,size=size,fontweight=weight,**k)
def phase(ax,a,b,c=None):
 ax.axvspan(a,b,color=PEACH,zorder=-1,lw=0)
 if c is not None and c>b:ax.axvspan(b,c,color=PALE,zorder=-1,lw=0)
def emit(f,stem,vector=True,tif=True):
 # The physical width is always the 6.5 inch type area, plus no outside caption.
 f.savefig(PRE/(stem+'_preview.png'),dpi=154)
 f.savefig(FIG/(stem+'.png'),dpi=600)
 if vector:
  f.savefig(FIG/(stem+'.svg'))
 if tif:
  im=Image.open(FIG/(stem+'.png')).convert('RGB')
  im.save(FIG/(stem+'.tif'),compression='tiff_lzw',dpi=(600,600))
 plt.close(f)
def jsonread(p):return json.loads(Path(p).read_text(encoding='utf8'))
def readcsv(p):return list(csv.DictReader(open(p,newline='',encoding='utf8')))
def plotfile(name):return np.load(ROOT/'runs'/name/'processed.npz')
