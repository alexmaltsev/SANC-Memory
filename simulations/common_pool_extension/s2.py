from canvas import *
O="#d65c08"; B="#0756bb"
d=dict(np.load('results/map.npz'))
p=Page();items=[];xs=[498,1422];vs=[];counts=[]
p.line(960,106,960,970,GRID,2)
p.line(44,95,1876,95,GRID,2)
for j,tag in enumerate(['normal','no_pump']):
 x=xs[j]
 p.text(x,143,['Peripheral SR uptake intact','Peripheral SR uptake inhibited'][j],34,True)
 a=np.concatenate([d[tag+'_pre'][-2001:-1],d[tag][:-1],d[tag+'_wash'][:2001]])
 vs.append(a)
 v=a[:,12,0];u=a[:,0,0]
 hits=[np.where((t[:-1]<=0)&(t[1:]>0))[0] for t in a[:,:,0].T]
 assert all(((s>=2000)&(s<6000)).sum()==[10,0][j] for s in hits)
 counts.append(hits[12][(hits[12]>=2000)&(hits[12]<6000)])
 p.text(x+160,299,'Central APs',27,True)
 p.text(x+160,339,'during ACh',27,True)
 p.text(x+160,480,'4 s pulse',24,False,GRAY)
 p.text(x-155,568,'Membrane potential',23,True)
 items.append(chart(p,(x-349,617,738,22),(-2,6,[-2,0,2,4,6]),[
 ([(v,O,2.6),(u,B,2.25)],(-95,40),[-75,-50,-25,0,25],None,B,159),
 (a[:,0,1],(-.06,2.3),[0,1,2],None,GREEN,120)],22,shade=[(0,4,'#ffede2')]))
p.line(40,975,1880,975,GRID,2)
signal(p,40,1026,'C  Center, mV',O,24);signal(p,291,1026,'P  Corner, mV',B,24);signal(p,550,1026,'Corner network SR Ca, mM',GREEN,24)
scale(p,1148,1026,'Map, mV',VLUT,'−80','20',22,138)
p.text(1644,1026,'Time from ACh onset, s',24,True)
g,ink=compile_charts(p,items)
def frame(t):
 z=gettime(t,[(0,-2),(6,0),(7,0),(11,.55),(23,4),(24,4),(30,6),(33,6)])
 q=Page(p.pix);i=int(round((z+2)*1000));on=0<=z<4
 q.text(55,48,'Before ACh' if z<0 else 'ACh applied' if on else 'Washout',33,True,RED if on else GRAY,'left')
 q.text(960,48,'0.1 µM ACh   |   Central 3 × 3 cells',31,True,RED if on else DARK)
 q.text(1855,48,(f'{z:+.2f} s').replace('-','−'),32,True,DARK,'right')
 for j,x in enumerate(xs):
  for k,v in enumerate(vs[j][i,:,0]):
   xx=x-335+k%5*72;yy=186+k//5*72
   co=VLUT[int(np.clip((v+80)*2.55,0,255))];col=sk.Color(int(co[2]),int(co[1]),int(co[0]),255)
   q.rect(xx,yy,69,69,col)
   if k in [0,12]:q.text(xx+34,yy+34,'C' if k==12 else 'P',25,True,White)
  q.rect(x-265,256,217,217,'#ffad35' if on else '#c2c6cb',5 if on else 2)
  q.text(x+160,410,'—' if z<0 else str(sum(counts[j]<i)),60,True,DARK)
  g[j].show(q,ink,z)
 return q
do(frame,2,33,'Local cholinergic inhibition of central pacemaker cells',[9,23,31])
