"""Illustrations from saved samples. No graphical dependencies."""
import csv,math
from pathlib import Path
base=Path(__file__).resolve().parent
navy='#19334d';blue='#1265aa';teal='#09806d';rust='#b24421';gray='#64758a'
out=['<svg xmlns="http://www.w3.org/2000/svg" width="1190" height="495" viewBox="0 0 1190 495"><rect width="1190" height="495" fill="#fff"/><g font-family="Helvetica,Arial,sans-serif">']
def txt(x,y,s,sz=15,c=navy,b=400,aligned='start'):
 out.append(f'<text x="{x}" y="{y}" font-size="{sz}" fill="{c}" font-weight="{b}" text-anchor="{aligned}">{s}</text>')
def ln(ps,c,w=2,dash='none'):
 out.append('<polyline points="'+' '.join(f'{x:.2f},{y:.2f}' for x,y in ps)+f'" style="stroke:{c};stroke-width:{w};fill:none;stroke-dasharray:{dash};stroke-linejoin:round"/>')
def dot(p,c):
 out.append(f'<circle cx="{p[0]}" cy="{p[1]}" r="5.3" fill="{c}" stroke="white" stroke-width="1.5"/>')
def axes(x0,x1,xs,ys,f,title,desc,xlab):
 txt(x0-35,38,title,21,navy,700);txt(x0-35,64,desc,15,gray)
 for y in ys:
  v=f(0,y)[1];ln([(x0,v),(x1,v)],'#dde4ed',1);txt(x0-11,v+5,str(y),14,gray,400,'end')
 for x in xs:
  u=f(x,0)[0];txt(u,414,str(x),14,gray,400,'middle')
 txt((x0+x1)/2,443,xlab,16,navy,600,'middle')
p=lambda w,c:(335+w*8080,390-(c-3.81)*1810)
axes(74,596,[-.03,-.015,0,.015,.03],[3.83,3.86,3.89,3.92,3.95],p,'(6,6)   Exchange pitchfork','C on the equal-mass branch • interval proof in SIX.md','Signed midpoint coordinate W')
pts=[]
for i,line in enumerate((base.parent/'checks/panels.dat').read_text().splitlines()):
 t=list(map(float,line.split()))
 if t[3]+t[4]>0 and i%12==0:pts.append((math.sqrt((t[3]+t[4])/2),(t[5]+t[6])/2))
top=3.94744271734413;bottom=3.827875426745948
for sign in (1,-1):
 ln([p(0,top)]+[p(w*sign,c) for w,c in pts]+[p(0,bottom)],blue,3.3)
for yy in (top,bottom):
 ln([p(0,yy-.014),p(0,yy+.014)],rust,3)
 dot(p(0,yy),rust)
txt(350,114,'C ≈ 3.94744',16,rust,600);txt(350,382,'C ≈ 3.82788',16,rust,600)
txt(335,221,'Two conjugate orbits',16,navy,500,'middle')
txt(335,245,'at each interior C',16,navy,500,'middle')
q=lambda t,c:(692+(t-14)*10.6,390-(c-2.56)*299)
axes(692,1158,[15,25,35,45,55],[2.7,2.9,3.1,3.3,3.5],q,'(5,2)   Long-period ends','C along two numerical traces • first part shown','Physical period P')
ln([q(14,2.75295784),q(58,2.75295784)],gray,1.5,'4 5')
for sign,col in ((-1,teal),(1,blue)):
 with (base/f'data/b52_{sign}_48_36.csv').open() as f:
  ln([q(float(r['P']),float(r['C'])) for r in csv.DictReader(f) if float(r['P'])<58],col,2.7)
dot(q(17.25979577,3.45094487),rust)
txt(747,109,'C ≈ 3.45094',16,rust,600)
txt(900,298,'C at L₄ and L₅  ≈  2.75296',16,gray,500)
for x,col,s in ((40,blue,'Closed smooth branch'),(274,rust,'Parent near each crossing'),(658,blue,'Initially increasing C'),(899,teal,'Initially decreasing C')):
 ln([(x,473),(x+25,473)],col,3);txt(x+34,478,s,15)
out.append('</g></svg>')
(base/'branches.svg').write_text('\n'.join(out))
