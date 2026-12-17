from bvp import *
from trace import Curve,bounds
from multiprocessing import Pool
from collections import Counter
def symmetry(z):
 a=z[:-2].reshape(-1,4)
 def test(e):
  b=a[::-1]*[e,-e,-e,e]
  b[:,1]+=pi+2*pi*round((a[0,1]-b[0,1]-pi)/(2*pi))
  return np.max(abs(b-a))
 return min(test(1),test(-1))
def point(r,n=16,sub=13):
 idx,m,v,k,j,l,*rest=r
 a=Curve(m,(int(k),int(j)),1200,l)
 z=convert(a,np.array(rest[:5]),n)
 o=Orbit(m,a.k,z,sub)
 # small substep BVP only; ignore ill-resolved conversions
 if norm(o.ev(z)[0])>.05:raise ArithmeticError()
 return z,o
def one(t):
 r,d=t
 idx,m,v,k,j,l,*_=r
 try:
  z,o=point(r)
  equal=m==.5 and k==j and abs(r[6])>1e-6
  top=-1e5;er=0;minsym=1e3;turn=0;last=0;maxP=0;dist=0
  for i,s,b,u,res,it in o.march(z,d,.042,360):
   if i==0:
    if norm((b-z)*o.w)>.002:return
    init=b
   c=b[-2];sym=symmetry(b) if equal else -1
   if c>top:
    top=c;si=i;sy=sym;tp=o.P;ts=u[-2];col=min(abs(np.sinh((b[-6]+1j*b[-5]))),abs(np.sinh((b[0]+1j*b[1]))))
   if u[-2]*last<0:turn+=1
   last=u[-2]
   minsym=min(sym,minsym);er=max(er,o.E);maxP=max(maxP,o.P)
   dist=norm((init-b)*o.w)
   if er>1e-5 or o.P>65 or b[-1]>80 or b[-1]<.1:break
   if not equal and (i>=100 or (turn and c<top-.08)):break
  return [int(idx),d,m,int(k),int(j),v,r[7],i,s,turn,top,si,tp,sy,ts,col,minsym,c,last,o.P,maxP,dist,er]
 except (ArithmeticError,ValueError,np.linalg.LinAlgError):return
def tasks(roots):
 seen=Counter()
 for r in roots:
  _,m,v,k,j,l,w,c,*_=r
  if m==.5 and k==j and abs(w)>1e-6:
   if v<-3:continue
   yield r,1;yield r,-1;continue
  key=(m,k,j) if v>0 else (m,v)
  if seen[key]>=(1 if v>0 else 2):continue
  seen[key]+=1
  yield r,1
if __name__=='__main__':
 print('id d mu k j grid start steps s turns top index Ptop symtop dtop coltop minsym final dC P maxP dist defect',flush=True)
 with Pool(28) as p:
  for r in p.imap(one,tasks(np.loadtxt('roots.txt')),chunksize=1):
   if r:print(*r,flush=True)
