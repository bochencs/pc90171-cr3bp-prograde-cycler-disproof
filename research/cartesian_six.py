"""Direct physical-time sanity check of the top and nearby branches. No regularization, Taylor code or interval claims."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root

def field(t, state):
    x,y,u,v,X,Y,U,V = state
    ax,ay,AX,AY = x+2*v,y-2*u,X+2*V,Y-2*U
    for d in (x+.5,x-.5):
        r2 = d*d+y*y
        g = .5/(r2*np.sqrt(r2))
        w = 3*(d*X+y*Y)/r2
        ax -= g*d
        ay -= g*y
        AX -= g*(X-w*d)
        AY -= g*(Y-w*y)
    return u,v,ax,ay,U,V,AX,AY

def axis(t,z):
    return z[1]

def flight(y,c,t,sgn,w=0.0):
    u=sgn*np.sqrt(y*y+2/np.hypot(.5,y)-c-w*w)
    z=[0.,y,u,w,0.,0.,-w/u,1.]
    a=solve_ivp(field,(0,t),z,method='DOP853',rtol=2.5e-14,atol=2.5e-16,events=axis)
    if not a.success:
        raise ArithmeticError(a.message)
    return a

def residual(m,sgn):
    y,c,t=m
    a=flight(y,c,t,sgn)
    z=a.y[:,-1]
    # Vertical velocity derivative of horizontal velocity at the y=0 event.
    odd=z[6]-field(t,z)[2]*z[5]/z[3]
    return z[1],z[2],odd

def crossing(h,c,p,sgn):
    f=lambda m:residual(m,sgn)
    def event(v):
        a=flight(*v,p/4+.04,sgn)
        j=np.argmin(abs(a.t_events[0]-p/4))
        z=a.y_events[0][j]
        return z[2],z[6]-field(0,z)[2]*z[5]/z[3],a.t_events[0][j]
    b=root(lambda v:event(v)[:2],[h/2,c],tol=1e-12,options={'eps':1.e-16})
    y,c=b.x
    vx,odd,t=event(b.x)
    err=max(abs(vx),abs(odd))
    print('crossing h C P maxResidual' ,2*y,c,4*t,err)
    assert err<1e-8 and abs(2*y-h)<1e-6
    a=flight(y,c,t,sgn)
    print('terminal x y vx vy',*a.y[:4,-1])
    hits=[(z[0],z[3]) for z in a.y_events[0] if z[0]<-.5]
    print('left outer (x,vy) in one flight',hits)
    if sgn<0:
        assert len(hits)==3 and all(v<0 for _,v in hits)
        for dc in (-1.e-4,1.e-4):
            def parent(v):
                return f((v[0],c+dc,v[1]))[:2]
            b=root(parent,[y,t],tol=1.e-11)
            yy,tt=b.x
            print('parent C P oddDerivative',c+dc,4*tt,f((yy,c+dc,tt))[-1])
            assert np.linalg.norm(parent(b.x),np.inf)<1e-8
        # At fixed nonzero w solve both opposite vertical-velocity flights for
        # the common y,C and the two physical flight times. Negation swaps them.
        for w in (.005,.01):
            def hit(v,d):
                a=flight(v[0],v[1],t+.045,sgn,d*w)
                j=np.argmin(abs(a.t_events[0]-t))
                return a.y_events[0][j][2],a.t_events[0][j]
            def pair(v):
                a,b=hit(v,1)[0],hit(v,-1)[0]
                return .5*(a+b),.5*(a-b)/w
            b=root(pair,[y,c-w*w],tol=1e-10)
            yy,cc=b.x
            t1,t2=hit(b.x,1)[1],hit(b.x,-1)[1]
            err=np.linalg.norm(pair(b.x),np.inf)
            print('asymmetric |w| C P (C-Ctop)/w^2 maxResidual',w,cc,2*(t1+t2),(cc-c)/w**2,err)
            assert err<1e-8 and cc<c

if __name__=='__main__':
    crossing(.16139291,3.947442,14.9635,-1)

