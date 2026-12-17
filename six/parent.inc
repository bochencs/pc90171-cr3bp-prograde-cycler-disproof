
using M6=V<V<I,6>,6>;
M6 product(Panel& p,int i,int j){
 if(j==i+1){
  M6 out;
  for(int a=0;a<6;a++)for(int b=0;b<6;b++)out[a][b]=p.L[i].M[a][b];
  return out;
 }
 int k=(i+j)/2;auto u=product(p,k,j),v=product(p,i,k);
 M6 out={};
 for(int a=0;a<6;a++)for(int b=0;b<6;b++)for(int c=0;c<6;c++)out[a][b]=out[a][b]+u[a][c]*v[c][b];
 return out;
}
void parent(int index){
 double H=(2*index+1)*0x1p-18;
 auto& big=*new Panel;
 big.h=H;big.dx=0x1p-18;
 anchor(big.l,H-big.dx);anchor(big.r,H+big.dx);anchor(big.b,H);big.prepare();
 double h=H,dx=0x1p-25;
 auto& p=*new Panel;
 for(int j=0;j<5;j++){
  anchor(p.b,h);
  h-=p.b.z[0]/(index<30000?.0325:-.005295);
 }
 check(abs(h-H)+dx<.999*big.dx,"h");
 p.h=h;p.dx=dx;p.narrow=true;
 anchor(p.l,h-dx);anchor(p.r,h+dx);anchor(p.b,h);
 critical=h<.2;
 p.prepare();
 for(int j=0;j<5+12*(N+1);j++){
  int u=j-5;
  auto val=[&](Point&b){return u<0?b.z[j]:b.x[u/12][u%12];};
  check((I(val(p.b),val(p.rad))-I(val(big.b))).mag()<val(big.rad),"subbox");
 }
 {
  feclearexcept(FE_ALL_EXCEPT);
  p.setup();p.bound();
  printf("h=%.14g q=%.7g ratio=%.7g ",h,p.qlip,p.ratio);
  check(p.qlip<.01&&p.ratio<.97,"narrow");
  check(abs(p.b.z[0])<.001*p.rad.z[0]&&p.rad.z[0]<.08*dx,"center");
  check(critical?p.slope[0].lo()>.01:p.slope[0].hi()<-.004,"slope");
  check(abs(p.b.z[4]-(critical?3.947443:3.827875))+p.rad.z[4]<.00002,"C");
  check(abs(h-(critical?.161393:.327616))+dx<.000001,"h bound");
  auto M=product(p,0,N);
  iX x;
  for(int i=0;i<12;i++)x[i]=I(p.b.x[N][i],p.rad.x[N][i]);
  Taylor<I> t;t.run(x,0,I(p.b.z[4],p.rad.z[4]),1);
  auto f=t.coeff(1);
  // Endpoint B and q on S=0, varying initial h and p at B=p=0, C fixed.
  auto event=[&](int j,int k){return M[j][k]-f[j]*M[1][k]/f[1];};
  I fq=p.g[2];
  auto row=[&](int j){return event(j,0)*p.a+event(j,1)-event(j,5)*p.g[5]/fq;};
  printf("%d",index);
  I qh=row(5), bh=row(2), bp=event(2,4);
  auto between=[](I x,double l,double u){return x.lo()>l+1.e-8&&x.hi()<u-1.e-8;};
  if(critical)check(between(qh,-1.02,-.97)&&between(bh,-1.27,-1.24)&&between(bp,.40,.41),"upper");
  else check(between(qh,7.,8.)&&between(bh,14.,15.)&&between(bp,-.032,-.027),"lower");
  for(I v:{fq,f[1],qh,bh,bp}){
   printf(" [%.10g,%.10g]",v.lo(),v.hi());
   check(abs(v.x)>v.r,"nonzero");
  }
  check(!fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW),"fp");puts("");
 }
 delete &p;delete &big;
}
