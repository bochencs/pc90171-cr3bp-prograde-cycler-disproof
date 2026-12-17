"""Run from this directory after compiling lc.cpp as lc.so."""
import numpy as np,ctypes as ct,sys
from scipy.optimize import root,brentq
from scipy.linalg import norm
sys.path.insert(0,'..')
import verify_pc90171 as cert
m0=float(cert.MBASE+cert.EPS)
seed=np.r_[np.array(cert.SEED,float),0.]
lib=ct.CDLL('./lc.so')
lib.shoot.argtypes=[ct.c_void_p]+[ct.c_double]*6+[ct.c_int]*2
def leg(m,X,Y,w,C,T,n,sample=False):
 a=np.empty((n+1 if sample else 1,5))
 if not lib.shoot(a.ctypes.data,X,Y,w,C,T,m,n,sample):raise ValueError()
 return a if sample else a[0]
def bounds(m):
 def f(d):return d-m-(1-m)*np.sign(d)/d**2-m*np.sign(d-1)/(d-1)**2
 x,l,z=[brentq(f,a,b) for a,b in [(-2,-1.e-8),(1.e-8,1-1.e-8),(1+1.e-8,3)]]
 y=brentq(lambda s:1-(1-m)/np.hypot(l,s)**3-m/np.hypot(l-1,s)**3,0,2)
 def c(y):return (l-m)**2+y*y+2*(1-m)/np.hypot(l,y)+2*m/np.hypot(l-1,y)
 return x-m,l-m,z-m,c(y),c(0)
class Curve:
 def __init__(self,m=m0,k=(5,5),n=400,fixed=None):
  self.m,self.k,self.n,self.fixed=m,k,n,fixed
  self.l=bounds(m)[1]
 def side(self,z,i,sample=False):
  X,C,T,S,Y=z
  X,w=(X,0.) if self.fixed is None else (self.fixed,X)
  return leg(1-self.m if i else self.m,-X if i else X,Y,-w if i else w,C,(T,S)[i],self.n,sample)
 def one(self,z,i):
  a,b,p,q,t=self.side(z,i)
  m=1-self.m if i else self.m
  if self.k[i]%2:return a,q,-m-b*b,2*p/b,t
  return b,p,a*a-m,2*q/a,t
 def eval(self,z):
  a,b,x,v,t=self.one(z,0)
  c,d,X,V,u=self.one(z,1)
  return np.array([a,b,c,d,x,v,t+u,-X,-V])
 def jac(self,z):
  h=1.e-6
  return np.array([(self.eval(z+d)-self.eval(z-d))/(2*h) for d in np.eye(5)*h]).T
 def near(self,z,idx=4):
  r=root(lambda p:np.r_[self.eval(p)[:4],p[idx]-z[idx]],z,tol=1.e-11)
  if norm(r.fun)>1.e-9:raise ValueError(r.message)
  return r.x
 def geom(self,z,i):
  a,b,p,q,t=self.side(z,i,True).T
  r=a*a+b*b
  # Signed closest approaches. At R'=0 use det(U,U') to see collision.
  d=a*p+b*q
  jj=np.where((d[:-1]<0)&(d[1:]>=0))[0]
  jj=jj[jj<self.n-1]
  L=(a*q-b*p)/np.hypot(p,q)
  return [min(r),*L[jj]]
 def march(self,z,sgn,ds=.012,num=600,metric='physical'):
  z=self.near(z)
  h=ds*.1
  def ev(z):
   a=self.eval(z)
   return a[:4],a[4:7] if metric=='physical' else z
  def frame(z,prev):
   J=self.jac(z)
   u=np.linalg.svd(J[:4])[2][-1]
   M=J[4:7] if metric=='physical' else np.eye(5)
   v=M@u
   k=norm(v)*(1 if (u[1]*sgn if prev is None else v@prev)>0 else -1)
   return J[:4],M,u/k,v/k
  J,M,u,v=frame(z,None)
  s=0.
  for i in range(num):
   f,g=ev(z)
   yield z,u,s
   while h>1.e-8:
    try:
     pred=z+h*u
     new=pred.copy()
     D=np.vstack((J,v@M))
     for it in range(10):
      ff,gg=ev(new)
      res=np.r_[ff,v@(gg-g)-h]
      if norm(res)<3.e-11:break
      if it==3 or it==6:
       j,b,*_=frame(new,v)
       D=np.vstack((j,v@b))
      new-=np.linalg.solve(D,res)
     else:raise ValueError()
     j,b,w,r=frame(new,v)
     if r@v<.992 or norm(gg-g-h*v)>.08*h or norm(new-pred)>.11*h*norm(u) or w@u<.977*norm(w)*norm(u) or max(abs(new-z))>.065:raise ValueError()
     break
    except (ValueError,np.linalg.LinAlgError,FloatingPointError):h*=.5
   else:return
   s+=norm(gg-g)
   z,J,M,u,v=new,j,b,w,r
   h=min(ds,h*1.23)
def survey(curve,z,sgn,num=450,ds=.018,metric='physical'):
 last=None
 for j,(p,u,s) in enumerate(curve.march(z,sgn,ds,num,metric)):
  g=[curve.geom(p,i) for i in range(2)]
  e=curve.eval(p)[4:]
  chk=np.r_[u[1],*e,*g[0][1:],*g[1][1:]]
  row=' '.join('%.7g'%x for x in [j,s,*p,u[1],*e])+str([np.array(a).round(5).tolist() for a in g])
  if j%25==0 or (last is not None and (len(last)!=len(chk) or min(last*chk)<0)):print(row,flush=True)
  last=chk
 print('last',row)
if __name__=='__main__':
 print(bounds(m0))
 for sign in (1,-1):survey(Curve(n=300),seed,sign)
