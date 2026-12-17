import io,os,math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import mathtext
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.utils import ImageReader
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
for key,font in [('s','Sans'),('b','Sans-Bold'),('r','Serif'),('rb','Serif-Bold')]:
 fm.registerFont(TTFont(key,'/usr/share/fonts/truetype/dejavu/DejaVu'+font+'.ttf'))
fm.registerFontFamily('s',normal='s',bold='b')
ink='#163044';sea='#007468';rust='#aa4029';blue='#3b649b';mute='#506879';fog='#eaf4f2'
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#bdc9ce','text.color':ink,'xtick.color':ink,'ytick.color':ink,'axes.labelcolor':ink})
C=Canvas('Stage16_Readiness.pdf',pagesize=(612,792));C.setTitle('Validation and manuscript plan for mean-tilted intervals');C.setAuthor('INTERVAL-COVERAGE')
num=0
def text(x,y,t,f='s',size=10,col=ink,align=0):
 C.setFont(f,size);C.setFillColor(HexColor(col));w=fm.stringWidth(t,f,size)
 C.drawString(x-align*w,y,t)
def box(x,y,w,h,col):C.setFillColor(HexColor(col));C.rect(x,y,w,h,fill=1,stroke=0)
def page(tag,title):
 global num,y
 if num:finish()
 num+=1;C.bookmarkPage(str(num));C.addOutlineEntry(title,str(num))
 text(46,756,'INTERVAL-COVERAGE     /     STAGE 16','b',8,sea);text(566,756,'17 DECEMBER 2026     •     RESEARCH PLAN','s',8,mute,1)
 box(46,744,520,1,ink);text(46,716,f'{num:02d}    /    '+tag.upper(),'b',9,sea)
 text(46,685,title,'rb',min(21,520/fm.stringWidth(title,'rb',1)));y=666
def finish():
 print(num,round(y));assert y>47
 box(46,43,520,.65,mute);text(46,26,'Validation and manuscript plan for mean-tilted intervals','s',8,mute);text(566,26,str(num),'b',9,sea,1);C.showPage()
def p(t,mode=0):
 global y
 inset=10 if mode==1 else 0
 size=9 if mode==2 else 10.3
 pr=Paragraph(t,ParagraphStyle('a',fontName='s',fontSize=size,leading=size*1.4,textColor=HexColor(mute if mode==2 else ink)))
 h=pr.wrap(520-2*inset,720)[1];y-=h+2*inset
 if inset:box(46,y,520,h+2*inset,fog);box(46,y,2,h+2*inset,sea)
 pr.drawOn(C,46+inset,y+inset);y-=10
def sub(t):
 global y
 y-=17;text(46,y,t,'b',12,sea);y-=8
def pic(buf,w=500,maxh=260):
 global y
 buf.seek(0);z=ImageReader(buf);a,b=z.getSize();w=min(w,maxh*a/b);h=w*b/a;y-=h
 C.drawImage(z,(612-w)/2,y,w,h,mask='auto');y-=10
def eq(t):
 buf=io.BytesIO();mathtext.math_to_image('$'+t+'$',buf,dpi=230,format='png',color=ink)
 pic(buf,510,16 if 'frac' not in t else 28)
def plot(maxh=240):
 u=io.BytesIO();plt.tight_layout();plt.savefig(u,format='png',dpi=210,bbox_inches='tight');plt.close();pic(u,512,maxh)
def tab(headers,rows,rh=20):
 global y
 widths=[max(fm.stringWidth(str(z),'s',9) for z in v)+15 for v in zip(headers,*rows)]
 widths=[v*520/sum(widths) for v in widths]
 for j,row in enumerate([headers]+rows):
  y-=rh;box(46,y,520,rh,ink if not j else ('#eff4f6' if j%2 else '#fafbfc'))
  x=46
  for i,(z,w) in enumerate(zip(row,widths)):
   t=str(z);font='b' if not j else 's';size=min(9,(w-9)/fm.stringWidth(t or ' ','b',1))
   text(x+w-6 if i else x+6,y+rh/2-3,t,font,size,'#ffffff' if not j else ink,int(i>0));x+=w
 y-=10
