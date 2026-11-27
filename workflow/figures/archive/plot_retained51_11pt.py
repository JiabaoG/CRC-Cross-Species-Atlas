#!/usr/bin/env python3
"""A4-native 11 pt layout only. Every evidence state is copied from completed v2."""
import argparse
from pathlib import Path
import csv,json,math,hashlib,collections,struct,re
from reportlab.graphics.shapes import Drawing,String,Rect,Circle,Line,Group
from reportlab.graphics import renderPDF,renderSVG
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont as RLFont
from reportlab.lib.colors import HexColor
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--source-data',type=Path,required=True)
parser.add_argument('--font-dir',type=Path,required=True)
parser.add_argument('--out',type=Path,required=True)
args=parser.parse_args()
SD=args.source_data
ROOT=args.out
OUT=ROOT/'figures'
ROOT.mkdir(parents=True,exist_ok=False)
OUT.mkdir()
(ROOT/'QA').mkdir()
(ROOT/'Source_Data').mkdir()
GROUPS=['TAM','Fibroblast','Epithelial','T cell','B cell','Endothelial']
PALETTE=dict(zip(GROUPS,['#D06F1C','#5E9568','#D98E98','#67B0BF','#7091B9','#8065AD']))
FONTS={'Arial':args.font_dir/'Arial.ttf','Arial-Bold':args.font_dir/'Arial Bold.ttf'}
FT={}
for name,p in FONTS.items():
 f=RLFont(name,str(p));pdfmetrics.registerFont(f);data=Path(p).read_bytes();n=struct.unpack_from('>H',data,4)[0];tables={}
 for i in range(n):
  tag,check,off,length=struct.unpack_from('>4sIII',data,12+16*i);tables[tag.decode()]=(off,length)
 fmt=struct.unpack_from('>h',data,tables['head'][0]+50)[0]
 FT[name]=(f.face,data,tables,fmt)
SETTINGS=dict(fontsize_pt=11,text_color='#000000',page_mm=[210,297],circle_outer_diameter_pt=7,circle_outline_pt=1,square_outer_side_pt=6,square_outline_pt=1,dash_length_pt=6,dash_width_pt=1.2,evidence_color='#448C99',unsupported_symbol_color='#7F888C',category_rotation_deg=75,row_pitch_pt=11.5,group_gap_pt=4,matrix_left_pt=166,column_pitch_pt=28.5,first_row_y_top_pt=166)
W,H=[v*72/25.4 for v in SETTINGS['page_mm']];d=Drawing(W,H);texts=[];symbols=[];plotted=[];fontsz=SETTINGS['fontsize_pt']
def read(p):
 with open(p,newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows):
 with open(p,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def glyph_bounds(s,font):
 # Tight ink rectangles from embedded TrueType glyf headers; no approximate font ascent box.
 face,data,tables,fmt=FT[font];scale=fontsz/face.unitsPerEm;advance=0;bounds=[]
 for ch in s:
  gid=face.charToGlyph[ord(ch)];loc=tables['loca'][0]
  if fmt==0:
   off=2*struct.unpack_from('>H',data,loc+2*gid)[0];nxt=2*struct.unpack_from('>H',data,loc+2*(gid+1))[0]
  else:off=struct.unpack_from('>I',data,loc+4*gid)[0];nxt=struct.unpack_from('>I',data,loc+4*(gid+1))[0]
  if nxt>off:
   contours,x0,y0,x1,y1=struct.unpack_from('>hhhhh',data,tables['glyf'][0]+off)
   bounds.append((advance+x0*scale,y0*scale,advance+x1*scale,y1*scale))
  advance+=face.charWidths[ord(ch)]*fontsz/1000
 return [min(b[0] for b in bounds),min(b[1] for b in bounds),max(b[2] for b in bounds),max(b[3] for b in bounds)]
def text(x,y,s,font='Arial',anchor='start',angle=0,kind='label'):
 # No font-size override exists: every actual text call uses 11pt and pure black.
 width=pdfmetrics.stringWidth(s,font,fontsz);shift=0 if anchor=='start' else -width if anchor=='end' else -width/2
 g=Group();g.add(String(shift,0,s,fontName=font,fontSize=fontsz,fillColor=HexColor('#000000')))
 a=math.radians(angle);c=math.cos(a);ss=math.sin(a);g.transform=(c,ss,-ss,c,x,H-y);d.add(g)
 b=glyph_bounds(s,font);poly=[]
 for xx,yy in [(b[0]+shift,b[1]),(b[2]+shift,b[1]),(b[2]+shift,b[3]),(b[0]+shift,b[3])]:poly.append([x+c*xx-ss*yy,H-y+ss*xx+c*yy])
 texts.append(dict(text=s,kind=kind,font=font,font_size_pt=fontsz,text_color='#000000',angle=angle,x=x,y_top=y,polygon_pdf_pt=poly))
def line(x1,y1,x2,y2,color='#DADDDD',width=.4):d.add(Line(x1,H-y1,x2,H-y2,strokeColor=HexColor(color),strokeWidth=width))
def symbol(x,y,state,location,key):
 col=SETTINGS['evidence_color'];gray=SETTINGS['unsupported_symbol_color'];yy=H-y
 if state=='ENRICHMENT_SUPPORTED':
  d.add(Circle(x,yy,3.5,fillColor=HexColor(col),strokeColor=None));style=dict(shape='circle',outer_size_pt=7,fill=col,stroke='none',stroke_width_pt=0)
 elif state=='GENE_SUPPORTED':
  d.add(Circle(x,yy,3,fillColor=None,strokeColor=HexColor(col),strokeWidth=1));style=dict(shape='circle',outer_size_pt=7,fill='none',stroke=col,stroke_width_pt=1)
 elif state=='TESTED_NO_POSITIVE_SIGNIFICANT_SUPPORT':
  line(x-3,y,x+3,y,color=gray,width=1.2);style=dict(shape='dash',outer_size_pt=6,fill='none',stroke=gray,stroke_width_pt=1.2)
 elif state=='UNVERIFIED_NOT_ASSESSED':
  d.add(Rect(x-2.5,yy-2.5,5,5,fillColor=None,strokeColor=HexColor(gray),strokeWidth=1));style=dict(shape='square',outer_size_pt=6,fill='none',stroke=gray,stroke_width_pt=1)
 else:raise ValueError(state)
 symbols.append(dict(location=location,evidence_key=key,evidence_state=state,x_pt=x,y_top_pt=y,**style))
cat=read(SD/'Retained51_functional_annotation.tsv');matrix=read(SD/'Retained51_functional_evidence_matrix.tsv');rules=json.loads((SD/'functional_category_rules_frozen.json').read_text())
assert len(cat)==51 and len(matrix)==663 and len(rules)==13
assert collections.Counter(r['role'] for r in cat)=={'PRIMARY':30,'SECONDARY':4,'CONTEXTUAL':17}
by={(r['cell_group'],r['GEP'],r['category_id']):r for r in matrix}
text(15,24,'Functional evidence across 51 retained human GEPs','Arial-Bold',kind='title')
text(15,42,'30 Primary, 4 Secondary and 17 Contextual GEPs',kind='subtitle')
for x,lab in [(44,'Cell group'),(110,'GEP'),(146,'Role'),(561,'Method')]:text(x,147,lab,anchor='middle',kind='header')
for j,r in enumerate(rules):text(166+(j+.5)*28.5,147,r['category_label'],angle=75,kind='category_header')
line(15,153,W-15,153,width=.6)
y=166
for i,group in enumerate(GROUPS):
 rows=[r for r in cat if r['cell_group']==group];top=y-5.75;bottom=y+(len(rows)-1)*11.5+5.75
 d.add(Rect(77,H-bottom,3,bottom-top,fillColor=HexColor(PALETTE[group]),strokeColor=None))
 text(44,(top+bottom)/2+3.3,group,'Arial-Bold',anchor='middle',kind='cell_group')
 for r in rows:
  text(110,y+3.3,r['GEP'],anchor='middle',kind='GEP');text(146,y+3.3,r['role'][0],anchor='middle',kind='role')
  method='O' if r['method']=='ORA' else 'G';text(561,y+3.3,method,anchor='middle',kind='method')
  for j,c in enumerate(rules):
   e=by[(group,r['GEP'],c['category_id'])];xx=166+(j+.5)*28.5;symbol(xx,y,e['evidence_state'],'matrix',e['evidence_key']);plotted.append(dict(**e,plot_x_pt=xx,plot_y_top_pt=y,method_display=method,role_display=r['role'][0]))
  y+=11.5
 if i<5:line(15,y-3.75,W-15,y-3.75);y+=4
line(15,y-4,W-15,y-4,width=.6)
# One shared legend, at the same actual symbol size and text size as the matrix.
for x,yy,state,label in [(19,789,'ENRICHMENT_SUPPORTED','Enrichment-supported'),(301,789,'GENE_SUPPORTED','Gene-supported only'),(19,807,'TESTED_NO_POSITIVE_SIGNIFICANT_SUPPORT','Tested; no positive support'),(301,807,'UNVERIFIED_NOT_ASSESSED','Unverified / not assessed')]:
 symbol(x,yy-3.3,state,'legend',state);text(x+10,yy,label,kind='legend')
text(15,829,'P: Primary; S: Secondary; C: Contextual.  G: GSEA; O: Top50 ORA.',kind='key')
# SAT on rotated glyph rectangles, avoiding false positives from axis-aligned header boxes.
def intersects(a,b,tol=.05):
 for p in [a,b]:
  for i in range(4):
   q=p[i];r=p[(i+1)%4];axis=(-(r[1]-q[1]),r[0]-q[0]);n=math.hypot(*axis)
   if n==0:continue
   axis=(axis[0]/n,axis[1]/n);aa=[x*axis[0]+y*axis[1] for x,y in a];bb=[x*axis[0]+y*axis[1] for x,y in b]
   if min(max(aa),max(bb))-max(min(aa),min(bb))<=tol:return False
 return True
outside=[x['text'] for x in texts if any(xx<0 or xx>W or yy<0 or yy>H for xx,yy in x['polygon_pdf_pt'])]
over=[]
for i,t in enumerate(texts):
 for u in texts[i+1:]:
  if intersects(t['polygon_pdf_pt'],u['polygon_pdf_pt']):over.append([t['text'],u['text']])
# Symbols must not contact actual text ink; test their bounding rectangles conservatively.
contacts=[]
for s in symbols:
 xx,yy=s['x_pt'],H-s['y_top_pt'];h=s['outer_size_pt']/2;hh=h if s['shape']!='dash' else s['stroke_width_pt']/2
 p=[[xx-h,yy-hh],[xx+h,yy-hh],[xx+h,yy+hh],[xx-h,yy+hh]]
 for t in texts:
  if intersects(p,t['polygon_pdf_pt']):contacts.append([s['evidence_key'],t['text']])
stem=OUT/'Retained51_functional_evidence_11pt_black_A4_v3'
renderPDF.drawToFile(d,str(stem.with_suffix('.pdf')));renderSVG.drawToFile(d,str(stem.with_suffix('.svg')))
svg=stem.with_suffix('.svg');raw=svg.read_text();tag=re.search(r'<svg\b[^>]*>',raw).group(0)
newtag=re.sub(r'\bwidth="[^"]*"','width="210mm"',tag);newtag=re.sub(r'\bheight="[^"]*"','height="297mm"',newtag)
newtag=re.sub(r'\bviewBox="[^"]*"',f'viewBox="0 0 {W:.15g} {H:.15g}"',newtag)
raw=raw.replace(tag,newtag,1).replace(f'scale(1,-1) translate(0,-{int(H)})',f'scale(1,-1) translate(0,-{H:.15g})',1)
# ReportLab SVG rounds percentage colours to integers; restore the exact PDF/source colours.
color_map={}
for color in list(PALETTE.values())+['#000000',SETTINGS['evidence_color'],SETTINGS['unsupported_symbol_color'],'#DADDDD']:
 key='rgb('+','.join(str(int(int(color[i:i+2],16)/255*100))+'%' for i in [1,3,5])+')';color_map[key]=color
seen=set(re.findall(r'rgb\([^)]*\)',raw));assert seen.issubset(color_map),seen-set(color_map)
for key,color in color_map.items():raw=raw.replace(key,color)
svg.write_text(raw)
write(ROOT/'Source_Data/Retained51_11pt_plot_data.tsv',plotted);write(ROOT/'Source_Data/symbol_registry.tsv',symbols)
(ROOT/'QA/text_registry.json').write_text(json.dumps(texts,ensure_ascii=False,indent=2)+'\n')
qa=dict(settings=SETTINGS,rows=51,symbols_matrix=663,roles=dict(collections.Counter(r['role'] for r in cat)),evidence_counts=dict(collections.Counter(r['evidence_state'] for r in matrix)),text_records=len(texts),text_outside_page=outside,rotated_glyph_overlap_pairs=over,symbol_text_contacts=contacts,min_vertical_circle_clearance_pt=11.5-7,matrix_sha256=sha(SD/'Retained51_functional_evidence_matrix.tsv'),pdf_sha256=sha(stem.with_suffix('.pdf')),svg_sha256=sha(stem.with_suffix('.svg')))
(ROOT/'QA/geometry_QA.json').write_text(json.dumps(qa,indent=2)+'\n');print(json.dumps(qa,indent=2));assert not outside and not over and not contacts
