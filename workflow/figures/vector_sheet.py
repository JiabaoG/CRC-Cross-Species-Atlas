"""Shared ReportLab/SVG drawing primitives from the frozen detailed marker figure."""
import math, csv, gzip
from xml.etree import ElementTree as ET
from reportlab.pdfbase import pdfmetrics
from reportlab.lib.colors import HexColor

INK='#18282B';SUB='#43565B';LINE='#D6DFE0';NA='#89979A';POINT_R=4.9
FONT={'r':'Arial','b':'Arial-Bold','i':'Arial-Italic'}
def read(p):
 with (gzip.open(p,'rt') if p.suffix=='.gz' else p.open()) as f:return list(csv.DictReader(f,delimiter='\t'))
def table(p,rows):
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def tag(k):return '{http://www.w3.org/2000/svg}'+k
def fmt(x):return f'{x:.4f}'
class Sheet:
 def __init__(self,pdf,w,h,title):
  self.pdf=pdf;self.w=w;self.h=h;self.texts=[];pdf.setPageSize((w,h))
  ET.register_namespace('','http://www.w3.org/2000/svg')
  self.svg=ET.Element(tag('svg'),width=f'{w:.4f}pt',height=f'{h:.4f}pt',viewBox=f'0 0 {w:.4f} {h:.4f}')
  ET.SubElement(self.svg,tag('title')).text=title;self.rect(0,0,w,h,'#FFFFFF')
 def rect(self,x,y,w,h,color):
  self.pdf.setFillColor(HexColor(color));self.pdf.rect(x,self.h-y-h,w,h,stroke=0,fill=1)
  ET.SubElement(self.svg,tag('rect'),x=fmt(x),y=fmt(y),width=fmt(w),height=fmt(h),fill=color)
 def line(self,x,y,xx,yy,color=LINE,lw=.5):
  self.pdf.setStrokeColor(HexColor(color));self.pdf.setLineWidth(lw);self.pdf.line(x,self.h-y,xx,self.h-yy)
  ET.SubElement(self.svg,tag('line'),x1=fmt(x),y1=fmt(y),x2=fmt(xx),y2=fmt(yy),stroke=color,**{'stroke-width':fmt(lw)})
 def circle(self,x,y,r,color,attributes=None):
  self.pdf.setFillColor(HexColor(color));self.pdf.circle(x,self.h-y,r,stroke=0,fill=1)
  ET.SubElement(self.svg,tag('circle'),cx=fmt(x),cy=fmt(y),r=fmt(r),fill=color,**(attributes or {}))
 def text(self,x,y,t,size=9.5,style='r',align='start',color=INK,rotation=0,kind='text'):
  f=FONT[style];p=self.pdf;p.saveState();p.translate(x,self.h-y);p.rotate(rotation);p.setFillColor(HexColor(color));p.setFont(f,size)
  {'start':p.drawString,'end':p.drawRightString,'middle':p.drawCentredString}[align](0,0,t);p.restoreState()
  attrs={'x':fmt(x),'y':fmt(y),'font-family':'Arial, Helvetica, sans-serif','font-size':fmt(size),'text-anchor':align,'fill':color}
  if style=='b':attrs['font-weight']='bold'
  if style=='i':attrs['font-style']='italic'
  if rotation:attrs['transform']=f'rotate({-rotation} {fmt(x)} {fmt(y)})'
  ET.SubElement(self.svg,tag('text'),attrs).text=t
  width=pdfmetrics.stringWidth(t,f,size);x0={'start':0,'end':-width,'middle':-width/2}[align]
  asc,desc=pdfmetrics.getAscentDescent(f,size);ang=math.radians(-rotation)
  corners=[(x+u*math.cos(ang)-v*math.sin(ang),y+u*math.sin(ang)+v*math.cos(ang)) for u,v in [(x0,-asc),(x0+width,-asc),(x0+width,-desc),(x0,-desc)]]
  self.texts.append((t,kind,size,corners))
 def cross(self,x,y):
  for d in [-1,1]:self.line(x-2.0,y-d*2,x+2.,y+d*2,NA,.75)
def overlap(a,b):
 # Separating-axis test for both rotated and unrotated text extents.
 for poly in [a,b]:
  for p,q in zip(poly,poly[1:]+poly[:1]):
   vx,vy=q[1]-p[1],p[0]-q[0];mag=math.hypot(vx,vy)
   if not mag:continue
   vx/=mag;vy/=mag
   aa=[x*vx+y*vy for x,y in a];bb=[x*vx+y*vy for x,y in b]
   if min(max(aa),max(bb))-max(min(aa),min(bb))<.15:return False
 return True
