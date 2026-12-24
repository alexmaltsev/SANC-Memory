"""Common full-HD drawing primitives. Images are drawn from numeric model arrays."""
from pathlib import Path
import sys, os, math, numpy as np,json,subprocess as sp, time
from functools import lru_cache
here=Path(__file__).resolve().parent

import skia as sk
from PIL import Image
os.chdir(here)
W,H=1920,1080

OUT=here/'Movies'
OUT.mkdir(exist_ok=True,parents=True)
FPS=30
BLUE='#002be0';GREEN='#007943';RED='#d52014';DARK='#141619';GRAY='#4e5459';MID='#78828e';GRID='#dce1e5';LINE='#a7b0b5';ORANGE='#db6a22';PALE='#fce6d8';PALEBLUE='#ddebf7';White='#ffffff'
@lru_cache(None)
def colour(s):
 if isinstance(s,int):return s
 return 0xff000000+int(s[1:],16)
@lru_cache(None)
def font(sz,bold=False):
 face=sk.Typeface.MakeFromFile('C:/Windows/Fonts/arial'+('bd' if bold else '')+'.ttf')
 f=sk.Font(face,float(sz))
 f.setSubpixel(True);f.setEdging(sk.Font.Edging.kAntiAlias)
 return f
@lru_cache(None)
def paint(co,width=0):
 p=sk.Paint(Color=colour(co),AntiAlias=True)
 if width:
  p.setStyle(sk.Paint.kStroke_Style);p.setStrokeWidth(width);p.setStrokeCap(sk.Paint.kRound_Cap);p.setStrokeJoin(sk.Paint.kRound_Join)
 return p
def colarr(s):
 return np.array([int(s[5:7],16),int(s[3:5],16),int(s[1:3],16),255],np.uint8)
def blend(c1,c2,u):
 u=np.clip(u,0.,1.)
 return np.rint((1-u)*colarr(c1)+u*colarr(c2)).astype('uint8')
def gradient(stops):
 return np.array([np.interp(np.linspace(0,1,256),np.linspace(0,1,len(stops)),[colarr(s)[i] for s in stops]) for i in range(4)]).T.round().astype('uint8')
VLUT=gradient(['#000000','#ff0000'])
CLUT=gradient(['#00190f','#004c2d','#008949','#50ce7e','#d6ffe1'])
ALUT=gradient(['#091c27','#135863','#119582','#58ceaa','#d5ffe9'])
class Page:
 def __init__(self,raw=None):
  self.pix=np.empty((H,W,4),np.uint8) if raw is None else raw.copy()
  self.surf=sk.Surface(self.pix);self.c=self.surf.getCanvas()
  if raw is None:self.c.clear(sk.ColorWHITE)
 def text(self,x,y,s,sz=28,b=False,co=DARK,align='center'):
  f=font(sz,b);s=str(s);width=f.measureText(s)
  left=x-width*{'left':0,'center':.5,'right':1}[align]
  if left<-1 or left+width>W+1:raise RuntimeError((s,left,width))
  self.c.drawString(s,float(left),float(y+sz*.34),f,paint(co))
 def line(self,x,y,x1,y1,c=DARK,w=1.4):
  self.c.drawLine(x,y,x1,y1,paint(c,w))
 def rect(self,x,y,a,b,c,w=0):
  self.c.drawRect(sk.Rect.MakeXYWH(x,y,a,b),paint(c,w))
 def oval(self,x,y,a,b,c,w=0):
  self.c.drawOval(sk.Rect.MakeXYWH(x,y,a,b),paint(c,w))
 def capsule(self,x,y,a,b,c,w=0):
  self.c.drawRoundRect(sk.Rect.MakeXYWH(x,y,a,b),min(a,b)/2,min(a,b)/2,paint(c,w))
 def path(self,points,c,w=0):
  p=sk.Path();p.moveTo(*points[0])
  for pt in points[1:]:p.lineTo(*pt)
  if not w:p.close()
  self.c.drawPath(p,paint(c,w))
 def arrow(self,x1,y1,x2,y2,c=GREEN,w=5,tip=16):
  a=math.atan2(y2-y1,x2-x1)
  self.line(x1,y1,x2-math.cos(a)*tip*.7,y2-math.sin(a)*tip*.7,c,w)
  self.path([(x2,y2)]+[(x2-math.cos(a+q)*tip,y2-math.sin(a+q)*tip) for q in [-.48,.48]],c)
 def image(self,x,y,a):
  self.pix[y:y+a.shape[0],x:x+a.shape[1]]=a
 def preview(self,name):
  im=Image.fromarray(self.pix[:,:,[2,1,0]]);im.resize((1280,720),Image.Resampling.LANCZOS).save(name+'.png')
def header(p,num,title):
 p.text(54,49,'Movie S'+str(num),34,True,DARK,'left')
 p.line(229,25,229,71,LINE,2)
 p.text(255,49,title,36,True,DARK,'left')
 p.line(54,92,W-54,92,LINE,1.5)
def status(p,t,msg,co=GRAY):
 p.text(1608,49,msg,27,True,co,'right')
 p.text(1860,49,(f'{t:+.2f}' if abs(t)>.0001 else '0.00').replace('-','−')+' s',33,True,DARK,'right')
def scale(p,x,y,lab,lut,lo,hi,sz=22,length=200):
 p.text(x,y,lab,sz,True,DARK,'right')
 x+=15
 p.text(x+46,y,lo,sz-1,False,DARK,'right')
 x+=56
 p.image(int(x),int(y)-9,np.tile(lut[np.linspace(0,255,length).astype(int)],(18,1,1)))
 p.rect(x,y-9,length,18,MID,1)
 p.text(x+length+10,y,hi,sz-1,False,DARK,'left')
def signal(p,x,y,label,c,sz=23):
 p.line(x,y,x+40,y,c,4);p.text(x+53,y,label,sz,True,DARK,'left')
def valfmt(n):
 if n==0:return '0'
 return ('%g'%n).replace('-','−')
def chart(base,rect,domain,signals,ticks,shade=None,guide=True):
 """signals: (series, limits, tick_values, label, color); values cover whole x domain."""
 x,y,w,h=rect
 a,b,xt=domain
 xx=lambda t:x+w*(t-a)/(b-a)
 y1=y;rows=[]
 for arr,lim,ys,lab,col,ht in signals:
  yy=lambda z:y1+ht*(lim[1]-z)/(lim[1]-lim[0])
  if shade:
   for l,r,co in shade:
    l=max(l,a);r=min(r,b)
    if r>l:base.rect(xx(l),y1,xx(r)-xx(l),ht,co)
  for u in xt:base.line(xx(u),y1,xx(u),y1+ht,GRID,1.1)
  for t in ys:
   base.line(x,yy(t),x+w,yy(t),GRID,1.15)
   base.text(x-10,yy(t),valfmt(t),ticks,False,GRAY,'right')
  base.line(x,y1,x,y1+ht,MID,1.3);base.line(x,y1+ht,x+w,y1+ht,MID,1.1)
  if guide:base.line(xx(0),y1,xx(0),y1+ht,'#979fa4',1.55)
  if lab:
   for q,z in enumerate(lab.split('\n')):
    base.text(x-63,y1+ht/2+((q-.5) if '\n' in lab else 0)*ticks*1.12,z,ticks,True,col,'right')
  rows.append((arr,lim,col,y1,ht));y1+=ht+h
 bot=y1-h
 for u in xt:base.text(xx(u),bot+21,valfmt(u),ticks,False,GRAY)
 return ((x,y,w,bot-y),a,b,rows)
class Graph:
 def __init__(self,info,scene):
  self.rect,self.a,self.b,self.rows=info;x,y,w,h=self.rect
  for data,(vmin,vmax),co,y1,ht in self.rows:
   series=data if isinstance(data,list) else [(data,co,2.1)]
   for ar,c,width in series:
    if isinstance(ar,tuple):times,arr=ar
    else:arr=ar;times=np.linspace(self.a,self.b,len(ar))
    arr=np.asarray(arr);val=np.column_stack((x+(times-self.a)*w/(self.b-self.a),y1+ht*(vmax-arr)/(vmax-vmin)))
    assert val[:,1].min()>=y1-1 and val[:,1].max()<=y1+ht+1, (vmin,vmax,arr.min(),arr.max())
    # Preserve subpixel spikes and corners on both sides of every extremum.
    if len(arr)>w*3:
     group=max(1,len(arr)//(w*2))
     h0=len(arr)//group
     m=arr[:h0*group].reshape(-1,group)
     base=np.arange(h0)*group
     val=val[np.unique(np.r_[0,base+np.argmin(m,axis=1),base+np.argmax(m,axis=1),np.arange(h0*group,len(arr)),len(arr)-1])]
    scene.path(val.tolist(),c,width)
 def show(self,p,src,t,cursor=True):
  x,y,w,h=self.rect
  each=(t-self.a)/(self.b-self.a);end=x+int(round(w*np.clip(each,0.,1.)))
  p.pix[y-2:y+h+2,x-2:end+1]=src[y-2:y+h+2,x-2:end+1]
  if cursor and 0<=each<=1:p.line(end,y-4,end,y+h+4,'#171a1d',2.15)
def compile_charts(base,items):
 src=Page(base.pix)
 return [Graph(z,src) for z in items],src.pix
def phase(t,pause=False):
 if t<0:return 'Stimulation',RED
 if pause:return 'Stimulus off',DARK
 return 'Recovery',BLUE
def gettime(s,knots):
 return float(np.interp(s,[v[0] for v in knots],[v[1] for v in knots]))
def point(a,t,fps):return a[int(np.clip(round(t*fps),0,len(a)-1))]
def trace(pre,post,selector=None):
 def pick(a):
  if selector is None:return a.mean(1)
  if isinstance(selector,int):return a[:,selector]
  return a[:,selector].mean(1)
 return np.r_[pick(pre)[:-1],pick(post)]
def events(t,d):
 return int(np.searchsorted(d['ts'],t,side='right'))
def times_for_repeat(d):
 return np.sort([a[1] for a in [d['ts'][d['cell']==i] for i in range(625)] if len(a)>1])
def export(fn,num,duration,title):
 dest=OUT/f'Movie_S{num}.mp4'
 tmp=here/f's{num}_render.mp4'
 argv=['ffmpeg','-nostdin','-hide_banner','-loglevel','error','-y','-f','rawvideo','-pix_fmt','bgra','-s',f'{W}x{H}','-r',str(FPS),'-i','-','-an','-vf','scale=in_range=full:out_range=tv:out_color_matrix=bt709,format=yuv420p','-colorspace','bt709','-color_primaries','bt709','-color_trc','bt709','-c:v','libx264','-preset','veryfast','-crf','14','-threads','5','-profile:v','high','-level:v','4.1','-g','60','-movflags','+faststart','-metadata','title=Movie S%d. %s'%(num,title),str(tmp)]
 p=sp.Popen(argv,stdin=sp.PIPE,bufsize=8*1024*1024)
 start=time.monotonic()
 try:
  for k in range(int(round(duration*FPS))):
   img=fn(k/FPS)
   p.stdin.write(memoryview(img.pix))
   if k%(FPS*5)==0:print(num,k//FPS,'of',duration,round(time.monotonic()-start,1),'s',flush=True)
 finally:
  p.stdin.close()
  code=p.wait()
 if code:raise RuntimeError(code)
 tmp.replace(dest)
 print('Done',dest,dest.stat().st_size,flush=True)
def do(fn,num,duration,title,times):
 if 'render' in sys.argv:export(fn,num,duration,title)
 else:
  for t in times:fn(t).preview('S%d_%s'%(num,t))


def top(p,z,action=None):
 label,co=phase(z,z==0)
 p.text(45,46,action or label,33,True,GREEN if action else co,'left')
 p.text(1870,46,(f'{z:+.2f}' if z else '0.00').replace('-','−')+' s',34,True,DARK,'right')
 p.text(490,46,'3 Hz, 20 pA',25,True,RED,'right')
 u=np.linspace(z-1,z,400)
 i=20*np.sin(u*math.pi*6)*(u<0)*(u>=-10)
 p.line(520,46,1420,46,GRID,2)
 p.path(list(zip(np.linspace(520,1420,400),46-i*1.47)),RED,3)
 p.line(1420,13,1420,79,DARK,2)
 p.line(42,92,1878,92,LINE)
domain=(-10,10,[-10,-5,0,5,10])
def footer(p,mean=''):
 signal(p,80,1034,mean+'Voltage, mV',BLUE,26)
 signal(p,535,1034,mean+'Network SR Ca, mM',GREEN,26)
 p.text(1540,1034,'Time from stimulus cessation, s',26,True)
