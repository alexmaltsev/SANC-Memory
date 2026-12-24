from canvas import *
a=[dict(np.load('results/vol_'+str(v)+'_200.npz')) for v in [.5,1,2]]
V=np.array([x['trace'][:,0] for x in a]);C=np.array([x['trace'][:,1] for x in a])
hits=[x['events_ms']/1000 for x in a]
for h,n in zip(hits,[2,17,19]):
 assert np.array_equal(np.floor((h[h<0]+10)*3),np.arange(30)) and sum(h>=0)==n
def cell(p,x,y,vol,v,ca):
 # The outline is schematic. The rectangular reservoir has area proportional to network SR volume.
 a=max(0.,min(1.,(v+72)/94.))
 co=blend('#8898b8',BLUE,a);bc=blend('#f5f8fb','#b6d6ff',a)
 colour1=sk.Color(int(co[2]),int(co[1]),int(co[0]),255)
 bc1=sk.Color(int(bc[2]),int(bc[1]),int(bc[0]),255)
 shape=sk.Path()
 shape.moveTo(x-253,y)
 shape.cubicTo(x-212,y-10,x-205,y-87,x-124,y-91)
 shape.cubicTo(x-58,y-96,x+46,y-94,x+121,y-91)
 shape.cubicTo(x+204,y-89,x+205,y-12,x+253,y)
 shape.cubicTo(x+206,y+17,x+201,y+88,x+119,y+91)
 shape.cubicTo(x+55,y+95,x-61,y+94,x-122,y+92)
 shape.cubicTo(x-208,y+87,x-209,y+12,x-253,y)
 shape.close()
 p.c.drawPath(shape,paint(bc1))
 p.c.drawPath(shape,paint(colour1,4.0+4*a))
 ht=62*vol;wd=306
 p.rect(x-wd/2,y-ht/2,wd,ht,White)
 p.rect(x-wd/2,y+ht/2-ht*ca/2.5,wd,ht*ca/2.5,'#22aa62')
 p.rect(x-wd/2,y-ht/2,wd,ht,'#006b37',2.5)
 for side in [-1,1]:
  for k in range(1,4):
   m=y+ht/2-k*ht*.25
   p.line(x+side*(wd/2-9),m,x+side*(wd/2),m,'#005f37',1.7)
