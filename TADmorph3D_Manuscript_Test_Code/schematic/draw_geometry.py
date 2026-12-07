from html import escape
from pathlib import Path

out = Path(__file__).resolve().with_name("event-geometry.svg")
ink, muted, baseline = "#122a3a", "#385567", "#597788"
red, green, blue = "#ad483c", "#22735f", "#24648d"
parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="724" viewBox="0 0 1160 724" role="img" aria-labelledby="title description">',
         '<title id="title">Four geometric changes between TAD boundary maps</title>',
         '<desc id="description">Four panels compare two samples between shared outer anchors. Fusion loses bin 65; separation gains bin 65; shift moves bin 30 to 34; complex combines the shift and the loss.</desc>']

def add(markup): parts.append(markup)
def rect(x,y,w,h,fill,stroke="none",r=0):
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{fill}" stroke="{stroke}"/>')
def text(x,y,value,size=17,color=ink,weight=400,anchor="start"):
    add(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" font-family="Arial, Liberation Sans, sans-serif">{escape(value)}</text>')
def line(x1,y1,x2,y2,color,width=2,dash=""):
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    add(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}" stroke-linecap="round"{extra}/>')
def dot(x,y,color,r=4):
    add(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{color}"/>')
def cross(x,y,color):
    line(x-4,y-4,x+4,y+4,color)
    line(x-4,y+4,x+4,y-4,color)

def panel(x,y,name,description,aa,bb,notes):
    w, h = 548, 254
    rect(x,y,w,h,"white","#cbd9e0",15)
    text(x+24,y+37,name,26,ink,700)
    text(x+24,y+63,description,16,muted)
    sx, ex = x+95,x+w-34
    to_x = lambda n: round(sx + (ex-sx)*n/100, 2)
    ay,by = y+128,y+199
    shared = sorted(set([0,100] + aa).intersection([0,100]+bb))
    for n in shared:
        line(to_x(n),ay+4,to_x(n),by-5,baseline,1.5,"4 5")
    for bins, yy, label, fill, edge in [(aa,ay,"A","#daedf1","#216278"),(bb,by,"B","#deeee8","#327161")]:
        text(x+26,yy-1,label,19,edge,700)
        pts = [to_x(n) for n in [0]+bins+[100]]
        for lo,hi in zip(pts,pts[1:]):
            tip = yy - min(36,10+0.09*(hi-lo))
            add(f'<polygon points="{lo},{yy} {(lo+hi)/2},{tip} {hi},{yy}" fill="{fill}" stroke="{edge}" stroke-width="1.8" stroke-linejoin="round"/>')
        line(sx,yy,ex,yy,edge,2)
        for n in [0]+bins+[100]:
            dot(to_x(n),yy,edge,3.8)
    for n in [0,100]:
        text(to_x(n),by+24,str(n),14,muted,400,"middle")
    for kind,n,k in notes:
        xx = to_x(n)
        if kind == "loss":
            line(xx,ay+6,xx,by-10,red,1.8,"4 4")
            cross(xx,by,red)
            text(xx,by+24,str(n),15,red,700,"middle")
        elif kind == "gain":
            line(xx,ay+8,xx,by-7,green,1.8,"4 4")
            add(f'<circle cx="{xx}" cy="{ay}" r="4.1" fill="white" stroke="{green}" stroke-width="2"/>')
            dot(xx,by,green,5)
            text(xx,by+24,str(n),15,green,700,"middle")
        else:
            kk = to_x(k)
            line(xx,ay+7,kk,by-7,blue,2)
            add(f'<path d="M{kk-5},{by-15} L{kk},{by-7} L{kk+4},{by-16}" stroke="{blue}" stroke-width="2" fill="none"/>')
            rect(kk+11,ay+15,77,23,"white","#d9e4e9",8)
            text(kk+49,ay+31,f"{n} → {k}",14,blue,700,"middle")
    if 30 in shared:
        text(to_x(30),by+24,"30",14,muted,400,"middle")

rect(0,0,1160,724,"#f4f7f9")
text(24,47,"Four geometric TAD boundary events",36,ink,700)
text(25,76,"Two maps compared from sample A to B between conserved outer anchors",19,muted)
panel(24,99,"Fusion","Boundary at bin 65 is lost",[30,65],[30],[("loss",65,None)])
panel(588,99,"Separation","Boundary at bin 65 is gained",[30],[30,65],[("gain",65,None)])
panel(24,368,"Shift","One matched boundary moves four bins",[30],[34],[("shift",30,34)])
panel(588,368,"Complex","One shift and one boundary loss",[30,65],[34],[("shift",30,34),("loss",65,None)])
line(26,661,59,661,baseline,2,"4 4")
text(68,666,"Conserved boundary",17,muted)
cross(272,661,red)
text(286,666,"Loss",17,muted)
dot(365,661,green,5)
text(379,666,"Gain",17,muted)
line(465,661,489,661,blue,2)
add('<path d="M483,656 L489,661 L483,666" stroke="#24648d" stroke-width="2" fill="none"/>')
text(500,666,"Paired displacement",17,muted)
text(25,698,"Coordinates are bins relative to the left anchor. Triangles represent domains.",16,muted)
add("</svg>")
out.write_text("\n".join(parts)+"\n",encoding="utf-8")
