import numpy as np,ctypes as ct,sys
from numpy.linalg import norm,solve
from scipy.integrate import cumulative_trapezoid
from pilot import get
lib=ct.CDLL('./birk.so')
lib.flow.argtypes=[ct.c_double]*3+[ct.c_int]*2+[ct.c_void_p]*5
lib.flow.restype=ct.c_double
pi=np.pi
def unwrap(Z,V):
 # Lift through both branch points, in order from the junction
 X=np.empty_like(Z)
 for i,z in enumerate(Z):
  last=X[i-1] if i else z
  h=lambda r:r+2j*pi*round((last-r).imag/(2*pi))
  w=h(z);v=h(-z)
  if abs(w-last)>abs(v-last):w=v;V[i]*=-1
  if i and abs(w-last)<.02 and abs(V[i]+V[i-1])<abs(V[i]-V[i-1]):w=2j*pi*round(last.imag/pi)-w;V[i]*=-1
  X[i]=w
 return X,V
def convert(curve,x,n):
 legs=[]
 for i in [1,0]:
  a,b,p,q,t=curve.side(x,i,True).T
  U=a+1j*b
  z=2*np.arccosh(U)
  V=2*(p+1j*q)*np.sinh(z.conj()/2)
  D=cumulative_trapezoid(1/np.abs(U**2-1),dx=x[i+2]/curve.n,initial=0)
  if i:z=1j*pi+z.conj();V=-V.conj()
  z,V=unwrap(z,V)
  if i:
   if z[0].imag<0:z=-z;V=-V
   z+=2j*pi*round((pi/2-z[0].imag)/(2*pi))
   z,V,D=z[::-1],V[::-1],-D[::-1]
  else:
   if abs(legs[0][-1,0]+z[0].real)<abs(legs[0][-1,0]-z[0].real):z=-z;V=-V
   z+=2j*pi*round((legs[0][-1,1]-z[0].imag)/(2*pi))
  legs.append(np.c_[z.real,z.imag,V.real,V.imag,D])
 a=np.r_[legs[0],legs[1][1:]]
 T=a[-1,-1]-a[0,-1]
 g=np.linspace(a[0,-1],a[-1,-1],n+1)
 return np.r_[np.column_stack([np.interp(g,a[:,-1],r) for r in a.T[:4]]).ravel(),x[1],T]
class Orbit:
 def __init__(self,m,k,z,sub):
  self.m,self.k,self.sub=m,k,sub
  n=self.n=(len(z)-6)//4
  self.bc=[]
  for i,j in enumerate(k[::-1]):
   idx=4*n*i
   self.bc.extend([(idx+1,pi*round(z[idx+1]/pi)),(idx+2,0)] if j%2 else [(idx,0),(idx+3,0)])
  self.w=np.r_[np.tile([1.,1.,1.,1.],n+1)/np.sqrt(n+1),1.,.08]
  self.base=np.zeros((len(z),len(z)))
  self.base[:4*n,4:4*n+4]=-np.eye(4*n)
  for i,(j,_) in enumerate(self.bc):self.base[4*n+i,j]=1
  self.ix=np.arange(4*n)
 def ev(self,z,save=False):
  n=self.n
  out=np.empty(n*4);J=np.empty((n*4,6));eg=np.empty((n+1,6))
  path=np.empty((n*self.sub,5)) if save else None
  P=2*lib.flow(self.m,*z[-2:],n,self.sub,z.ctypes.data,out.ctypes.data,J.ctypes.data,eg.ctypes.data,path.ctypes.data if save else None)
  if not np.isfinite(P) or not np.isfinite(J).all():raise ArithmeticError()
  self.P=P;self.E=abs(eg[:,0]).max()
  if save:self.path=path
  M=self.base.copy()
  M[self.ix[:,None],self.ix[:,None]//4*4+np.arange(4)]=J[:,:4]
  M[:4*n,-2:]=J[:,4:]
  M[-2,:4]=eg[0,1:5];M[-2,-2]=eg[0,5]
  F=np.r_[out-z[4:-2],[z[j]-t for j,t in self.bc],eg[0,0],0.]
  return F,M
 def correct(self,p,u,tol=3e-12):
  z=p.copy()
  for i in range(8):
   F,M=self.ev(z)
   M[-1]=u*self.w**2
   F[-1]=M[-1]@(z-p)
   if norm(F,np.inf)<tol:
    e=np.zeros(len(z));e[-1]=1
    v=solve(M,e);v/=norm(v*self.w)
    return z,v,norm(F,np.inf),i
   z-=solve(M,F)
  raise ArithmeticError()
 def march(self,z,d,cap=.025,steps=2000):
  u=np.zeros(len(z));u[-2]=d
  z,u,res,it=self.correct(z,u)
  start=z.copy();v0=u.copy()
  h=cap*.15;s=0
  for j in range(steps):
   yield j,s,z,u,res,it
   if s>.4 and norm((z-start)*self.w)<cap*1.2 and (v0*self.w)@(u*self.w)>.96:
    # independent cut solve from the final orbit, without resetting to start
    b,w,r,k=self.correct(z-v0*(((z-start)*self.w)@(v0*self.w)),v0)
    if norm((b-start)*self.w)<1e-6:
     yield j+1,s+norm((b-z)*self.w),b,w,r,k
     return
   while h>2.e-7:
    try:
     p=z+h*u
     b,w,r,k=self.correct(p,u)
     if norm((b-p)*self.w)>.13*h or (w*self.w)@(u*self.w)<.965 or np.max(abs(b[:-2]-z[:-2]))>.23:raise ArithmeticError()
     break
    except (ArithmeticError,np.linalg.LinAlgError):h*=.5
   else:return
   s+=norm((b-z)*self.w)
   z,u,res,it=b,w,r,k
   h=min(cap,h*1.25)
def trace(k,d,n,sub,cap=.024,N=3000):
 a,x=get(k,2048);z=convert(a,x,n)
 o=Orbit(a.m,a.k,z,sub)
 name=f'b{k}_{d}_{n}_{sub}'
 print('initial',o.bc,z[:4],z[-6:],norm(o.ev(z)[0]),o.P,o.E,flush=True)
 rows=[];states=[];last=0
 with open(name+'.csv','w') as f:
  print('index,s,C,T,P,dC,err,energy,distance,uL,vL,pL,qL,uR,vR,pR,qR',file=f)
  for j,s,b,v,r,it in o.march(z,d,cap,N):
   if not j:z=b.copy()
   row=[j,s,*b[-2:],o.P,v[-2],r,o.E,norm((b-z)*o.w),*b[-6:-2],*b[:4]]
   print(*row,sep=',',file=f)
   if j%100==0 or last*v[-2]<0:print(*row[:9],flush=True);f.flush()
   states.append(b);rows.append(row);last=v[-2]
   if b[-1]>150 or o.P>150:break
 print('end',*row[:9],flush=True)
 np.savez_compressed(name,z=states)
if __name__=='__main__':trace(*map(int,sys.argv[1:5]),*map(float,sys.argv[5:6]))
