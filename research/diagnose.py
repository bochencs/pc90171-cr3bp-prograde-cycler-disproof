from bvp import *
from scipy.optimize import brentq
from trace import bounds
def diagnostics(o,z):
 F,M=o.ev(z,True);n=o.n
 L=np.eye(4)
 for j in range(n):L=M[4*j:4*j+4,4*j:4*j+4]@L
 # Fixed-C tangent at right section. Project at left section along flow.
 r=o.bc[0][0];l=o.bc[2][0]%4
 v=M[-2,:4];a=np.eye(4)[:,[1-r,3-r]];a[r+2,:]=-v@a/v[r+2]
 f=M[-10:-6,-1]
 A=L@a
 H=(A-np.outer(f,A[l]/f[l]))[[1-l,3-l],:]
 D=np.diag([1.,-1.])
 P=D@solve(H,D@H)
 sv=np.linalg.svd(M[:-1],compute_uv=False)
 return np.trace(P),P,H,np.linalg.det(H),sv[-1]
def phys(m,y):
 u,v,p,q=y.T[:4];w=u+1j*v
 h=np.sinh(w)*.5
 return np.c_[.5-m+.5*np.cosh(w).real,.5*np.cosh(w).imag,((p+1j*q)/h.conjugate()).real,((p+1j*q)/h.conjugate()).imag]
def solve_turn(o,a,b):
 v=b-a;v/=norm(v*o.w)
 def at(s):return o.correct(a+s*v,v,2e-13)[:2]
 h=norm((b-a)*o.w)
 t=brentq(lambda s:at(s)[1][-2],0,h,xtol=3e-14)
 z,u=at(t)
 return z,u
def turns(k,d,n,sub):
 name=f'b{k}_{d}_{n}_{sub}'
 a,x=get(k,512)
 b=np.load(name+'.npz')['z'];o=Orbit(a.m,a.k,b[0],sub)
 r=np.loadtxt(name+'.csv',delimiter=',',skiprows=1)
 print(name,'nodes',len(r),'last',r[-1,:9],'max_defect',max(r[:,7]),'max_res',max(r[:,6]))
 for i in np.where(r[:-1,5]*r[1:,5]<0)[0]:
  if r[i,4]>77:break
  z,u=solve_turn(o,b[i],b[i+1])
  print('TURN',i,*z[-2:],o.P,'uL,qL',z[-6],z[-3],'tangentC',u[-2])
  if z[-2]<max(r[:,2])-.001 or d<0:continue
  print('hit physical',phys(a.m,z[-6:-2]))
  print('trace,DP,halfmap,det,sigma',*diagnostics(o,z))
  for h in [1e-4,1.e-5,1.e-6]:
   test=[]
   for sign in (-1,1):
    p,q,*_=o.correct(z+sign*h*u,u,2e-13)
    test.append((p[-2],q[-2],diagnostics(o,p)[0]))
   print('h',h,'curvature',(test[1][1]-test[0][1])/(2*h),'side',test)
 if k==52:
  for P in (35,55,75,95,115,135,150):
   z=b[np.argmin(abs(r[:,4]-P))]
   o.ev(z,True)
   y=phys(a.m,o.path)
   tri=np.array([[.5-a.m,np.sqrt(3)*s/2,0,0] for s in (-1,1)])
   col=np.array([[t,0,0,0] for t in bounds(a.m)[:3]])
   print('P',o.P,'C-C45',z[-2]-(3-a.m+a.m*a.m),'min 4D L3,1,2,5,4',*[np.min(norm(y-e,axis=1)) for e in np.r_[col,tri]])
if __name__=='__main__':
 np.set_printoptions(precision=12)
 for k in [52,55]:
  for d in (1,-1):
   for n,sub in [(36,28),(48,36)]:turns(k,d,n,sub)
