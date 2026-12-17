"""Continue the 48-segment data with doubled segment count and longer periods."""
from diagnose import *
def extend(d):
 a,x=get(52,512)
 b=np.load(f'b52_{d}_48_36.npz')['z']
 o=Orbit(a.m,a.k,b[0],36)
 def interp(z):
  o.ev(z,True)
  return np.r_[o.path[::18,:4].ravel(),z[-6:]]
 z=interp(b[-1]);u=z-interp(b[-2]);o=Orbit(a.m,a.k,z,44);u/=norm(u*o.w)
 print('j,C,P,T,deltaC,min4D_L4,residual,energy')
 for j in range(601):
  z,u,res,_=o.correct(z+(.03 if j else 0)*u,u)
  if j%10==0 or o.P>300:
   o.ev(z,True)
   y=phys(a.m,o.path)
   print(j,z[-2],o.P,z[-1],z[-2]-(3-a.m+a.m**2),min(norm(y-[.5-a.m,np.sqrt(3)/2,0,0],axis=1)),res,o.E,sep=',',flush=True)
  if o.P>300:break
if __name__=='__main__':extend(int(sys.argv[1]))
