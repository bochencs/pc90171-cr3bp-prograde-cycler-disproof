from breadth import *
from diagnose import solve_turn,diagnostics,phys
from multiprocessing import Pool
from scipy.optimize import brentq
def run(p):
 r,j=p
 try:
  z,o=point(r,32,26)
  x=bounds(o.m)[j]
  c=x*x+2*(1-o.m)/abs(x+o.m)+2*o.m/abs(x+o.m-1)
  best=1e3
  for i,s,b,v,res,it in o.march(z,1,.02,400):
   o.ev(b,True)
   dist=min(norm(phys(o.m,o.path)-[x,0,0,0],axis=1))
   best=min(best,dist)
   if v[-2]<0:
    t,u=solve_turn(o,last,b)
    return [int(r[0]),o.m,*o.k,[3,1,2][j],r[7],c,c-t[-2],o.P,best,i,'turn']
   last=b
   if o.P>85:break
  return [int(r[0]),o.m,*o.k,[3,1,2][j],r[7],c,c-b[-2],o.P,best,i,'limit']
 except (ArithmeticError,ValueError,np.linalg.LinAlgError,UnboundLocalError):return [int(r[0]),'unresolved']
def tune():
 a,x=get(52,2048);r=np.load('b52_1_36_28.npz')['z']
 o=Orbit(a.m,a.k,r[7],28)
 z,u=solve_turn(o,r[7],r[8])
 def turn(m,z,u):
  o.m=m
  def fun(t,who=False):
   p,v,*_=o.correct(z+u*t,u,1e-12)
   return (p,v) if who else v[-2]
  h=0.
  for i in range(12):
   v=fun(h)
   if abs(v)<1.e-10:break
   h-=v*1e-5/(fun(h+1e-5)-v)
  if abs(v)>1.e-8:raise ValueError()
  p,v=fun(h,True)
  if norm((p-z)*o.w)>.06:raise ValueError()
  return p,v
 for d in (1,-1):
  p,v=z,u
  for j in range(140):
   m=a.m+d*j*.00008
   try:
    t,w=turn(m,p,v)
    if t[-6]*p[-6]<0:
     lo,hi=sorted([m,m-d*.00008])
     mass=brentq(lambda k:turn(k,p,v)[0][-6],lo,hi,xtol=1.e-14)
     b,u0=turn(mass,p,v)
     print('candidate',mass,b[-2],o.P,b[-6],*diagnostics(o,b),flush=True)
    print(d,j,m,t[-2],t[-6],v[-2],flush=True)
    p,v=t,w
   except (ValueError,ArithmeticError):break
if __name__=='__main__':
 if len(sys.argv)>1:tune()
 else:
  a=np.loadtxt('roots.txt')
  cases=[]
  for j in (0,1,2):
   g=a[(a[:,2]<-(j+1))&(a[:,2]>-j-1.01)]
   for m in np.unique(g[:,1]):
    t=g[g[:,1]==m]
    cases.append((t[np.lexsort((t[:,11],-t[:,2]))[0]],j))
  with Pool(14) as pool:
   for r in pool.map(run,cases):print(*r)
