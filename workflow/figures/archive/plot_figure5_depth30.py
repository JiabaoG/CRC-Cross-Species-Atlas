"""Replace only the C axes in a SHA-bound vector master. No original figure is overwritten."""
import argparse, csv, hashlib, io, json, math, subprocess
from pathlib import Path
from xml.etree import ElementTree as ET
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from pypdf import PdfReader, PdfWriter, Transformation
from pypdf.generic import NameObject, DecodedStreamObject, RectangleObject

COLORS={'TAM':'#D06F1C','Fibroblast':'#5E9568','Epithelial':'#D98E98','T cell':'#67B0BF','B cell':'#7091B9','Endothelial':'#8065AD'}
TEAL,INK,RULE,AXIS='#448C99','#24333A','#CED8D9','#607178'
NS='http://www.w3.org/2000/svg'
ET.register_namespace('',NS)
ET.register_namespace('xlink','http://www.w3.org/1999/xlink')
for prefix,uri in [('dc','http://purl.org/dc/elements/1.1/'),('rdf','http://www.w3.org/1999/02/22-rdf-syntax-ns#'),('cc','http://creativecommons.org/ns#')]:
 ET.register_namespace(prefix,uri)
def svg(local):return '{'+NS+'}'+local
def obj(parent,tag,**attrs):return ET.SubElement(parent,svg(tag),{k.replace('_','-'):str(v) for k,v in attrs.items()})
def sha(b):return hashlib.sha256(b).hexdigest()
def rows(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def main():
 arg=argparse.ArgumentParser()
 arg.add_argument('--master',type=Path,required=True)
 arg.add_argument('--source',type=Path,required=True)
 arg.add_argument('--out',type=Path,required=True,help='New, previously unused directory')
 arg.add_argument('--font-dir',type=Path,required=True)
 arg.add_argument('--pdftoppm',type=Path,required=True)
 args=arg.parse_args();args.out.mkdir(parents=True,exist_ok=False)
 data=rows(args.source); stem=args.out/'Figure5_depth30'
 coeff={(r['cell_group'],r['GEP'],r['species']):float(r['spearman_rho']) for r in data}
 keys=list(dict.fromkeys((r['cell_group'],r['GEP']) for r in data))
 assert len(coeff)==len(data)==60 and len(keys)==30
 original_pdf=(args.master/'Figure5_mentor.pdf').read_bytes(); original_svg=(args.master/'Figure5_mentor.svg').read_bytes()
 assert sha(original_pdf)=='3d0145d487186affe92af6161a26f73bd74760a613ff332f05819ff31650bdf4'
 assert sha(original_svg)=='d006bf9c9fd209798d404c8adda5086bd8169d507e2ee074e8699d95f356d773'
 doc=ET.fromstring(original_svg);w,h=map(float,doc.attrib['viewBox'].split()[2:]);extra=54
 H=h+extra
 doc.set('height',f'{H:.6f}pt');doc.set('viewBox',f'0 0 {w} {H:.6f}')
 parent=doc.find(svg('g'));old=parent.find(f"{svg('g')}[@id='axes_3']")
 order=list(parent).index(old);parent.remove(old)
 new=ET.Element(svg('g'),{'id':'axes_3','aria-label':'Raw programme score and detection complexity in 30 primary GEPs'});parent.insert(order,new)
 bg=parent.find(f"{svg('g')}[@id='patch_1']/{svg('path')}")
 bg.set('d',f'M 0 0 H {w} V {H} H 0 Z')
 pdfmetrics.registerFont(TTFont('Arial',str(args.font_dir/'Arial.ttf')))
 pdfmetrics.registerFont(TTFont('Arial-Bold',str(args.font_dir/'Arial Bold.ttf')))
 buf=io.BytesIO(); c=canvas.Canvas(buf,pagesize=(w,H),invariant=True)
 labels=[];points=[]
 def line(x1,y1,x2,y2,color,width):
  obj(new,'line',x1=x1,y1=y1,x2=x2,y2=y2,stroke=color,stroke_width=width)
  c.setStrokeColor(HexColor(color));c.setLineWidth(width);c.line(x1,H-y1,x2,H-y2)
 def text(x,y,s,size=7.8,align='end',color=INK,bold=False):
  node=obj(new,'text',x=x,y=y,font_family='Arial, Helvetica, sans-serif',font_size=size,font_weight='bold' if bold else 'normal',text_anchor=align,fill=color);node.text=s
  font='Arial-Bold' if bold else 'Arial';c.setFont(font,size);c.setFillColor(HexColor(color))
  fn={'end':c.drawRightString,'middle':c.drawCentredString,'start':c.drawString}[align];fn(x,H-y,s)
  width=pdfmetrics.stringWidth(s,font,size);left=x-width if align=='end' else x-width/2 if align=='middle' else x
  asc,desc=pdfmetrics.getAscentDescent(font,size)
  labels.append({'text':s,'box':[left,y-asc,left+width,y-desc]})
 def marker(x,y,sp,g,l,v):
  info={'data-cell-group':l,'data-gep':g,'data-species':sp,'data-rho':str(v)}
  if sp=='human':
   obj(new,'circle',cx=x,cy=y,r=2.12,fill=TEAL,stroke=TEAL,stroke_width=.55,**info)
   c.setLineWidth(.55);c.setStrokeColor(HexColor(TEAL));c.setFillColor(HexColor(TEAL));c.circle(x,H-y,2.12,fill=1,stroke=1)
  else:
   xy=[(x,y-3),(x+3,y),(x,y+3),(x-3,y)]
   obj(new,'polygon',points=' '.join(f'{a},{b}' for a,b in xy),fill='none',stroke=INK,stroke_width=.7,**info)
   path=c.beginPath();path.moveTo(x,H-y+3)
   for a,b in xy[1:]:path.lineTo(a,H-b)
   path.close();c.setLineWidth(.7);c.setStrokeColor(HexColor(INK));c.drawPath(path,fill=0,stroke=1)
  points.append(dict(group=l,GEP=g,species=sp,x=x,y=y,rho=v))
 x0,x1=348.100157,527.924409
 xmin=min(-.04,min(coeff.values())-.035);xmax=max(1.025,max(coeff.values())+.035)
 def X(v):return x0+(v-xmin)/(xmax-xmin)*(x1-x0)
 y=229.0;pitch=10.35;ys={};groups={}
 for l,g in keys:
  if l not in groups:
   if groups:y+=4.2
   groups[l]=[]
  ys[l,g]=y;groups[l].append(y);y+=pitch
 top,bottom=min(ys.values())-5.5,max(ys.values())+6.5
 for n in range(math.ceil(xmin*4),math.floor(xmax*4)+1):
  t=n/4;x=X(t)
  line(x,top,x,bottom,RULE,.38);line(x,bottom,x,bottom+3.5,AXIS,.5)
  text(x,bottom+12.0,f'{t:.2f}',7.6,'middle')
 line(x0,bottom,x1,bottom,AXIS,.55)
 for l,gr in groups.items():text(310,(gr[0]+gr[-1])/2+2.55,l,7.7,color=COLORS[l],bold=True)
 for l,g in keys:
  y=ys[l,g];text(x0-4,y+2.55,g,7.7)
  hval=coeff[l,g,'human'];mval=coeff[l,g,'mouse']
  dx=X(mval)-X(hval)
  if abs(dx)>5.5:
   sign=1 if dx>0 else -1
   line(X(hval)+2.25*sign,y,X(mval)-3.25*sign,y,RULE,.8)
  for sp,val in [('human',hval),('mouse',mval)]:marker(X(val),y,sp,g,l,val)
 text((x0+x1)/2,bottom+25.2,'Spearman ρ (raw score vs. detected genes)',7.9,'middle')
 for i,a in enumerate(labels):
  x,y,xx,yy=a['box'];assert x>240 and xx<w and y>215 and yy<H-4,a
  for b in labels[:i]:
   l,t,r,bottom2=b['box'];assert min(xx,r)<=max(x,l) or min(yy,bottom2)<=max(y,t),(a,b)
 assert len(points)==60 and all(xmin<q['rho']<xmax for q in points)
 c.showPage();c.save()
 # The frozen Matplotlib PDF has no tagged axes. On this exact content stream only,
 # excise the old C background, points, ticks and group labels; retain headings and legends.
 writer=PdfWriter();page=writer.add_page(PdfReader(io.BytesIO(original_pdf)).pages[0]);oldstream=page.get_contents().get_data()
 begin=b'/A1 gs 1 g 0 j 0 w 0 G 1 g\n\n348.100157 50.088189 m'
 end=b'0.1411764706 0.2 0.2274509804 rg 0.1411764706 0.2 0.2274509804 RG\n0.1411764706 0.2 0.2274509804 rg\nq\n1 0 -0 1 12.6481889764 522.0316929134 cm'
 assert oldstream.count(begin)==oldstream.count(end)==1
 i,j=oldstream.index(begin),oldstream.index(end);assert 0<i<j
 removed=oldstream[i:j];assert 'Endothelial'.encode('utf-16-be') in removed and 'Fibroblast'.encode('utf-16-be') in removed
 modified=DecodedStreamObject();modified.set_data(oldstream[:i]+oldstream[j:])
 page.replace_contents(modified)
 page.add_transformation(Transformation().translate(0,extra))
 page.mediabox=RectangleObject([0,0,w,H]);page.cropbox=RectangleObject([0,0,w,H])
 page.merge_page(PdfReader(io.BytesIO(buf.getvalue())).pages[0])
 writer.add_metadata({'/Title':'Figure 5. Technical validation of human-reference programme scores'})
 with stem.with_suffix('.pdf').open('wb') as f:writer.write(f)
 ET.ElementTree(doc).write(stem.with_suffix('.svg'),encoding='utf-8',xml_declaration=True)
 subprocess.run([str(args.pdftoppm),'-r','450','-png','-singlefile',str(stem.with_suffix('.pdf')),str(stem)],check=True)
 (args.out/'geometry.json').write_text(json.dumps(dict(width_pt=w,height_pt=H,original_height_pt=h,x_min=xmin,x_max=xmax,axis_left=x0,axis_right=x1,labels=labels,points=points),indent=2))
if __name__=='__main__':main()
