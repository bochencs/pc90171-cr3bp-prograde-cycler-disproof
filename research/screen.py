from trace import *
from multiprocessing import Pool
from collections import Counter
def fit(t):
 idx,row=t
 m,v,k,j,l,*x=row
 k=int(k);j=int(j)
 try:
  a=Curve(m,(k,j),230,l)
  x=np.array(x)
  X,L,Z,lo,hi=bounds(m)
  if not lo<x[1]<hi:return
  if (1-m)/np.hypot(l+m,x[-1])**3+m/np.hypot(l+m-1,x[-1])**3<=1:return
  z=a.near(x+np.array([1e-5,0.,0.,0.,0.]) if abs(x[0])<1.e-9 else x,1)
  if norm(z-x)>.15 or min(z[2:4])<.3:return
  a.n=570
  t=a.near(z+np.array([1e-6,0.,0.,0.,0.]) if abs(z[0])<1.e-9 else z,1)
  if norm(t-z)>1e-4:return
  P=0;clear=1;speed=1;wall=2
  for i,count in enumerate((k,j)):
   A,b,p,q,clock=a.side(t,i,True).T
   P+=2*clock[-1]
   r=A*A+b*b
   xx=A*A-b*b
   xx=xx-m if i==0 else 1-m-xx
   wall=min(wall,min(xx)-X,Z-max(xx))
   if wall<1e-6 or min((L-xx[1:])*(1-2*i))<1e-7:return
   clear=min(clear,min(r))
   if clear<1e-9:return
   hh=np.where(A[:-2]*A[1:-1]<=0)[0].tolist()
   if 2*len(hh)+(count%2)!=count:return
   if count%2:hh.append(-1)
   if max(b[hh]*p[hh])>=-1e-6:return
   speed=min(speed,min(abs(p[hh])))
   qq=np.where(b[:-2]*b[1:-1]<=0)[0].tolist()
   if not count%2:qq.append(-1)
   if len(qq):speed=min(speed,min(abs(q[qq])))
   if speed<1e-5:return
  return [idx,m,v,k,j,l,*t,P,clear,speed,wall]
 except (ValueError,RuntimeError,ArithmeticError):return
def candidates():
 r=np.loadtxt('raw.txt')
 rng=np.random.default_rng(2257)
 # Stratify by mass, energy and ordered pair. Deliberately oversample equal mass.
 seen=Counter()
 for i in rng.permutation(len(r)):
  m,v,k,j,l,w,c,T,S,y=r[i]
  if k>8 or j>8:continue
  key=(m,v,k,j)
  if m==.5 and k==j:
   if w<-1.e-8:continue
  elif seen[key]>=(2 if v<0 else 1):continue
  seen[key]+=1
  yield int(i),r[i]
if __name__=='__main__':
 with Pool(30) as p:
  for i,row in enumerate(p.imap(fit,candidates(),chunksize=8)):
   if row:print(*row,flush=True)
   if i%500==0:print(i,file=sys.stderr,flush=True)
