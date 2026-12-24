from data1 import *
title='Effect of network SR volume on post-stimulus firing'
p=Page();items=[]
xs=[342,960,1578]
for k,x,l in zip([0,1,2],xs,['50%','100%','200%']):
 p.text(x,142,l+' network SR volume',32,True)
 items.append(chart(p,(x-238,410,510,26),domain,[(V[k],(-110,42),[-100,-50,0,40],None,BLUE,202),(C[k],(-.03,2.5),[0,1,2],None,GREEN,156)],23,shade=[(-10,0,'#fff3ec')]))
 p.text(x-117,875,'Evoked APs',26,True)
 p.text(x+117,875,'APs after stimulus',26,True)
for u in [651,1269]:p.line(u,121,u,977,GRID,2)
footer(p)
g,ink=compile_charts(p,items)
def frame(t):
 z=gettime(t,[(0,-10),(.7,-10),(11,0),(12.3,0),(16,1.7),(26,10),(29,10)])
 q=Page(p.pix);top(q,z)
 for j,(k,x) in enumerate(zip([0,1,2],xs)):
  cell(q,x,282,[.5,1,2][j],point(V[k],z+10,1000),point(C[k],z+10,1000))
  g[j].show(q,ink,z)
  n=np.searchsorted(hits[k],z,side='right')
  q.text(x-117,941,min(n,30),47,True)
  q.text(x+117,941,'—' if z<0 else n-30,49,True,BLUE)
 return q
do(frame,1,29,title,[8,27])
