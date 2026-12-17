"""Proof for the new (5,2) branch. Run with python3 -IB. Only standard library."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify_pc90171 as v
v.BITS=432
v.I=1<<v.BITS
v.ONE=(v.I,0)
from verify_pc90171 import (F,ONE,I,Z,ball,add,sub,neg,mul,div,times,by,lower,upper,norm,dot,inside,
    require,constant,plus,minus,prod,scale,over,root,ratio,picard,series,evaluate)

def init(right,mu,params,C,wide):
    # parameters w, T, S, Y.  The extra independent variable is C.
    w,T,S,Y=params
    t=S if right else T
    m=sub(ONE,mu) if right else mu
    n=4 if wide else 1
    w,Y,C=(tuple([b]+[ONE if j==i else Z for j in range(n-1)]) for i,b in enumerate((w,Y,C)))
    X=constant(ball('-.113' if right else '.113'),n)
    if right:w=scale(w,-1)
    d=plus(X,constant(m,n))
    e=minus(d,constant(ONE,n))
    y2=prod(Y,Y)
    r=root(plus(prod(d,d),y2))
    s=root(plus(prod(e,e),y2))
    a=root(over(plus(r,d),2))
    b=ratio(Y,scale(a,2))
    potential=plus(plus(prod(X,X),y2),plus(
        ratio(constant(times(sub(ONE,m),2),n),r),ratio(constant(times(m,2),n),s)))
    vel=scale(root(minus(minus(potential,C),prod(w,w))),-1)
    p=over(plus(prod(a,vel),prod(b,w)),2)
    q=over(minus(prod(a,w),prod(b,vel)),2)
    return (a,b,p,q),m,C,t

def geo(right,i,n,tube,m,C):
    a,b,p,q=[z[0] for z in tube]
    aa,bb=mul(a,a),mul(b,b)
    R=add(aa,bb)
    x=sub(sub(aa,bb),m)
    def pos(*items):
        for y in items:require(lower(y)>0,right,i,'sign',y)
    def part(k):return 100*i<k*n
    require(upper(R)*10<7*I,right,i,'R')
    if right:
        require(inside(x,'-1.1','-.09'),i,'right')
        if part(28):pos(a)
        elif part(33):pos(neg(p),b)
        else:pos(neg(a))
        if part(94):pos(b)
        else:pos(neg(q))
    else:
        require(inside(x,'-1.1','.12'),i,'left')
        if part(1):
            pos(sub(mul(b,q),mul(a,p)))
            require(inside(times(mul(a,b),2),'-.15','.15'),i,'passage')
        else:require(upper(x)*1000<76*I,i,'post')
        if part(14):pos(a)
        elif part(19):pos(neg(p),b)
        elif part(60):pos(neg(a))
        elif part(65):pos(p,neg(b))
        elif part(96):pos(a)
        else:
            pos(neg(p))
            # h-j > -2 for the terminal comparison.
            require(upper(R)*4<I,i,'tail')
        if part(34):pos(b)
        elif part(40):pos(neg(q),neg(a))
        elif part(76):pos(neg(b))
        elif part(81):pos(q,a)
        elif part(96):pos(b)

E=F('1e-30')
SMALL=F('1e-63')
# Each row in the input file has w,T,S,Y,C,mu (all exact rationals).
def inputs():
    data=[list(map(F,line.split())) for line in Path(__file__).with_name('boxes.txt').read_text().splitlines()]
    require(len(data)==3 and all(len(row)==6 for row in data))
    m=data[1][5]
    for k,row in enumerate(data):
        require(row[5]==m and row[4]==data[1][4]+(k-1)*E)
        require(max(abs(a-b) for a,b in zip(row[:4],data[1][:4]))<74*E)
    return data
def integrate(right,x,m,C,t,wide,n,N,start=0,end=None):
    require(lower(t)>0 and n%100==0)
    for i in range(start,n if end is None else end):
        splits=2 if not (right or wide) and (i*100<8*n or 76*n<=i*100<95*n) else 1
        h=by(t,n*splits)
        for _ in range(splits):
            tube=picard(x,m,C,h)
            if wide:geo(right,i,n,tube,m,C)
            x=tuple(evaluate(u,w[-1],h) for u,w in zip(series(x,m,C,N),series(tube,m,C,N)))
        if (i+1)%100==0:
            print('R' if right else 'L',i+1,'of',n,'max radius (display only)',max(b[1] for j in x for b in j)/I,flush=True)
    return x
def point(row):
    u=list(map(ball,row))
    x,m,C,t=init(False,u[5],u[:4],u[4],False)
    mid=integrate(False,x,m,C,t,False,1000,83,end=500)
    L=integrate(False,mid,m,C,t,False,1000,83,start=500)
    x,m,C,t=init(True,u[5],u[:4],u[4],False)
    R=integrate(True,x,m,C,t,False,300,62)
    F0=[L[0][0],L[3][0],R[1][0],R[2][0]]
    print('point residual < (scaled by 1e65, display only)',max(map(norm,F0))*10**65/I,'b * 1e60',L[1][0][0]*10**60/I,'radius',L[1][0][1]*10**60/I,flush=True)
    return mid,F0,L[1][0]
def wide_run(row,mid,sections=False):
    par=[ball(x,100*E) for x in row[:4]]
    mu,energy=ball(row[5]),ball(row[4],E)
    require(inside(mu,'.4456','.4457') and inside(energy,'3.44','3.45'))
    require(inside(par[1],18,19) and inside(par[2],6,7))
    require(inside(par[0],'.39','.4') and inside(par[3],'.08','.09'))
    left,m,C,t=init(False,mu,par,energy,True)
    H=integrate(False,left,m,C,t,True,1000,32,end=500)
    field=series(H,m,C,1)
    center=[]
    # Restart at T/2. First enclose values by the mean value theorem.
    # The first and second jets are for FIXED elapsed durations.
    for i,col in enumerate(H):
        slope=[col[1],col[2],col[3],field[i][1][0]]
        shift=dot(slope,[ball(0,j*E) for j in (100,100,1,50)])
        val=add(mid[i][0],shift)
        center.append((val,)+tuple(ONE if i==j else Z for j in range(5)))
    C2=(energy,Z,Z,Z,Z,ONE)
    G=integrate(False,center,m,C2,t,True,1000,32,start=500)
    f=series(G,m,C2,1)
    L=[]
    for i,col in enumerate(G):
        partials=[dot(col[1:],[H[j][k] for j in range(4)]+[ONE if k==3 else Z]) for k in (1,2,3)]
        L.append((col[0],partials[0],f[i][1][0],Z,partials[1],partials[2]))
    right,m,C,t=init(True,mu,par,energy,True)
    G=integrate(True,right,m,C,t,True,300,25)
    f=series(G,m,C,1)
    R=[(u[0],u[1],Z,w[1][0],u[2],u[3]) for u,w in zip(G,f)]
    require(inside(L[2][0],'-.53','-.52') and inside(R[0][0],'-.63','-.61'))
    require(inside(R[3][0],'-.27','-.25'))
    if sections:return L,R
    return [L[0][1:],L[3][1:],R[1][1:],R[2][1:]],L[1][1:]
def check_wide(rows,db):
    A=[[ball(F(x,10**6)) for x in r] for r in (
        (0,-221634,-77125,194080),(-1899367,542136,-672349,1691927),
        (0,-206529,-3781158,-175984),(0,-6068,49029,-123379))]
    cols=list(zip(*rows))
    defect=max(sum(norm(sub(ONE if i==j else Z,dot(a,col))) for j,col in enumerate(cols[:4])) for i,a in enumerate(A))
    ac=max(norm(dot(a,cols[4])) for a in A)
    bnorm=sum(map(norm,db[:4]))
    print('defect, C bound, b bound (display only)',defect/I,ac/I,bnorm/I,flush=True)
    require(100*defect<I and ac<75*I and bnorm<16*I)
    return A
def check_point(i,A,result):
    mid,f,b=result
    require(max(norm(dot(a,f)) for a in A)<I*SMALL/2)
    test=add(b,ball(0,16*SMALL))
    if i==1:require(inside(test,'9e-61','1.1e-60'))
    else:require(inside(test,'-1.5e-59','-1.4e-59'))
    print('point',i-1,'contraction and sign PASS',flush=True)
def prelim(m):
    def force(x):
        x=F(x)
        d=x+m
        return x-(1-m)/(abs(d)*d)-m/(abs(d-1)*(d-1))
    require(force('-1.1')>0>force('1.1') and force('.076')<0<force('.077'))
    require(F('.523')**2+F('.15')**2<F('.545')**2)
    require(F('.479')**2+F('.15')**2<F('.503')**2)
    require(2*F('.554')/F('.545')+2*F('.445')/F('.503')>F('3.7'))
    require(3+F('.077')**2<F('3.44'))
def main():
    data=inputs()
    prelim(data[1][5])
    base=point(data[1])
    A=check_wide(*wide_run(data[1],base[0]))
    check_point(1,A,base)
    for i in (0,2):
        check_point(i,A,point(data[i]))
    print('ALL (5,2) COLLISION BRANCH CHECKS PASSED')
if __name__=='__main__':main()
