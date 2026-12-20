"""Rebuild the vector figure. The paper and verification scripts do not need ReportLab."""
import math
from pathlib import Path
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor, white
from verify import block_signed
from matcher import first_change, Matcher

pdfmetrics.registerFont(TTFont('Vera', str(Path(reportlab.__file__).parent/'fonts'/'Vera.ttf')))
c = Canvas("profiles.pdf", pagesize=(482, 166), invariant=1)
c.setTitle("Bias window and type profile")
black, cool, warm = [HexColor(h) for h in ('#192733','#0B6971','#B04722')]
axis, grid = [HexColor(h) for h in ('#5F6871','#DDE3E5')]


def label(x, y, text, align='center', size=8.3, color=black):
    c.setFont('Vera',size)
    c.setFillColor(color)
    {'center':c.drawCentredString, 'left':c.drawString,
     'right':c.drawRightString}[align](x,y,text)


def segment(x, y, u, v, color, width=.55):
    c.setLineWidth(width)
    c.setStrokeColor(color)
    c.line(x,y,u,v)


def frame(x0, a, b, high, xs, ys, name, panel):
    w, h, y0 = 202, 111, 26
    def xy(x,y):
        return x0+w*(x-a)/(b-a), y0+h*y/high
    for y in ys:
        _, yp = xy(0,y)
        segment(x0,yp,x0+w,yp,grid,.46)
        label(x0-6,yp-2.7,f'{y:g}','right')
    for x in xs:
        xp, _ = xy(x,0)
        segment(xp,y0,xp,y0-3,axis)
        label(xp,y0-13,f'{x:g}')
    segment(x0,y0,x0+w,y0,axis)
    segment(x0,y0,x0,y0+h,axis)
    label(x0+w/2,1.5,name,size=9.5)
    label(x0-3,y0+h+12,panel,'left',9.4)
    return xy


def curve(xy, xs, ys, color, width, dashed=False):
    c.setStrokeColor(color)
    c.setLineWidth(width)
    c.setDash([3,2] if dashed else [])
    p = c.beginPath()
    for i,(x,y) in enumerate(zip(xs,ys)):
        (p.moveTo if i==0 else p.lineTo)(*xy(x,y))
    c.drawPath(p,stroke=1,fill=0)
    c.setDash([])


def mark(x,y,color,r,hollow):
    c.setStrokeColor(color)
    c.setFillColor(white if hollow else color)
    c.setLineWidth(.75)
    c.circle(x,y,r,stroke=1,fill=1)


left = frame(27,-3,3,.405,range(-3,4),[0,.1,.2,.3,.4],'a','(a)')
xs = [(i-180)/60 for i in range(361)]
m = Matcher(*first_change())
for n,color,dash in [(16,warm,True),(64,cool,False)]:
    d, t, _ = m.profile(n)
    ys = []
    for a in xs:
        p = .5+a/n
        weights = [p**k*(1-p)**(n-k) for k in range(n+1)]
        ys.append(sum(w*e for w,e in zip(weights,d))/(n*(weights[0]+weights[-1])))
    curve(left,xs,ys,color,1.45,dash)
curve(left,xs,[math.tanh(2*a)/(6*a) if a else 1/3 for a in xs],black,1.05)
right = frame(272,-1.5,1.5,1.025,[-1.5,-1,-.5,0,.5,1,1.5],[0,.25,.5,.75,1],'z','(b)')
xs = [(i-180)/120 for i in range(361)]
curve(right,xs,[math.erfc(math.sqrt(2)*abs(x)) for x in xs],black,1.05)
for n,color,r,hollow in [(2066,cool,1.25,False),(114,warm,2.25,True)]:
    row = block_signed(n)
    for k in range(0,n+1,2):
        z = (k-n/2)/math.sqrt(n)
        if abs(z)<1.48:
            y = abs(row[k])/2**(n//2)*32/27
            mark(*right(z,y),color,r,hollow)
for x,color,n in [(66,warm,16),(142,cool,64)]:
    curve(lambda x,y:(x,y),[x,x+16],[152,152],color,1.45,n==16)
    label(x+21,149,'n = '+str(n),'left')
for x,color,n in [(318,warm,114),(399,cool,2066)]:
    mark(x,152,color,2.25,n==114)
    label(x+8,149,'n = '+str(n),'left')
c.showPage()
c.save()

