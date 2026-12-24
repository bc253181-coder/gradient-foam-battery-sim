// 二维 Voronoi 泡沫：共旋梁 + 端部塑性铰 + 节点接触，刚性柱冲击。单位 SI，厚度方向取 1 m。
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static double E=70e9,SY=193e6,RHO=2700;
int main(int c,char**v){ // in out R mass v0 tend nframes
 FILE*f=fopen(v[1],"r");int n,m;double W,H;fscanf(f,"%d %d %lf %lf",&n,&m,&W,&H);
 double*x=calloc(n,8),*y=calloc(n,8),*q=calloc(n,8),*vx=calloc(n,8),*vy=calloc(n,8),*w=calloc(n,8),*fx=calloc(n,8),*fy=calloc(n,8),*mz=calloc(n,8),*M=calloc(n,8),*J=calloc(n,8),*tn=calloc(n,8),*x0=calloc(n,8),*y0=calloc(n,8);
 int*a=malloc(4*m),*b=malloc(4*m);double*t=malloc(8*m),*L=malloc(8*m),*b0=malloc(8*m),*p1=calloc(m,8),*p2=calloc(m,8),*pu=calloc(m,8);
 for(int i=0;i<n;i++){fscanf(f,"%lf %lf",x+i,y+i);x0[i]=x[i];y0[i]=y[i];}
 for(int e=0;e<m;e++)fscanf(f,"%d %d %lf",a+e,b+e,t+e);fclose(f);
 double R=atof(v[3]),mp=atof(v[4]),v0=atof(v[5]),tend=atof(v[6]);int nf=atoi(v[7]);
 double dt=1e9,mass=0;
 for(int e=0;e<m;e++){double dx=x[b[e]]-x[a[e]],dy=y[b[e]]-y[a[e]];L[e]=hypot(dx,dy);b0[e]=atan2(dy,dx);
  double me=RHO*t[e]*L[e];mass+=me;for(int k=0;k<2;k++){int i=k?b[e]:a[e];M[i]+=me/2;J[i]+=me/2*(L[e]*L[e]/12+t[e]*t[e]/12);if(t[e]>tn[i])tn[i]=t[e];}}
 for(int e=0;e<m;e++){double A=t[e],I=t[e]*t[e]*t[e]/12,mi=fmin(M[a[e]],M[b[e]]),ji=fmin(J[a[e]],J[b[e]]);
  double k1=4*E*A/L[e],k2=48*E*I/pow(L[e],3),k3=12*E*I/L[e];double d=2/sqrt(fmax((k1+k2)/mi,k3/ji));if(d<dt)dt=d;}
 dt*=0.35;
 double hm=0;for(int i=0;i<n;i++)if(tn[i]/2>hm)hm=tn[i]/2;double px=W/2,py=H+R+hm+0.05e-3,pyi=py,pv=-v0;int steps=(int)(tend/dt),every=steps/nf;
 // 初始近邻排除：初始距离小于接触距离 1.05 倍的点对不计接触
 double cs=0;for(int i=0;i<n;i++)if(tn[i]>cs)cs=tn[i];cs*=1.05;int gx=(int)(W*1.8/cs)+2,gy=(int)(H*1.4/cs)+2;int*head=malloc(4*gx*gy),*nx=malloc(4*n);
 int*nbr=malloc(4*(size_t)n*64),*nn=calloc(n,4);
 FILE*o=fopen(v[2],"wb");int hd[4]={n,m,nf,0};fwrite(hd,4,4,o);
 double Fb=0,Fp=0,sFb=0,sFp=0,Emax=0;int cnt=0,fr=0;double peakb=0,peakp=0,minpy=py;double kc0=E*0.02;
 double tr=0;double Fbf=0,Fpf=0,pkb=0,pkp=0,tau=20e-6;
 for(int s=0;s<=steps;s++){
  memset(fx,0,8*n);memset(fy,0,8*n);memset(mz,0,8*n);
  for(int e=0;e<m;e++){int i=a[e],j=b[e];double dx=x[j]-x[i],dy=y[j]-y[i],l=hypot(dx,dy),be=atan2(dy,dx),r=be-b0[e];r-=2*M_PI*round(r/(2*M_PI));
   // 梁可能整体转过 pi，用节点转角的平均值解缠
   double qm=(q[i]+q[j])/2;r+=2*M_PI*round((qm-r)/(2*M_PI));
   double A=t[e],I=t[e]*t[e]*t[e]/12,Mp=SY*t[e]*t[e]/4,Np=SY*A,T1=q[i]-r,T2=q[j]-r,k=E*I/L[e];
   double m1=k*(4*(T1-p1[e])+2*(T2-p2[e])),m2=k*(2*(T1-p1[e])+4*(T2-p2[e]));
   if(fabs(m1)>Mp){double d=(m1-copysign(Mp,m1))/(4*k);p1[e]+=d;}
   m2=k*(2*(T1-p1[e])+4*(T2-p2[e]));if(fabs(m2)>Mp){double d=(m2-copysign(Mp,m2))/(4*k);p2[e]+=d;}
   m1=k*(4*(T1-p1[e])+2*(T2-p2[e]));m2=k*(2*(T1-p1[e])+4*(T2-p2[e]));
   double N=E*A/L[e]*(l-L[e]-pu[e]);if(fabs(N)>Np){pu[e]+=(N-copysign(Np,N))*L[e]/(E*A);N=copysign(Np,N);}
   // 结构阻尼
   double rv=((vx[j]-vx[i])*dx+(vy[j]-vy[i])*dy)/l;N+=0.03*sqrt(E*RHO)*A*rv;double dw=w[j]-w[i];double cd=0.08*sqrt(4*E*I/L[e]*fmin(J[i],J[j]));
   double Q=(m1+m2)/l,cx=dx/l,sy=dy/l;
   double qx=-sy*Q,qy=cx*Q; // 剪力垂直于弦，平衡两端弯矩
   fx[i]+=N*cx-qx;fy[i]+=N*sy-qy;fx[j]-=N*cx-qx;fy[j]-=N*sy-qy;
   mz[i]-=m1-cd*dw;mz[j]-=m2+cd*dw;}
  // 接触
  if(s%20==0){for(int i=0;i<gx*gy;i++)head[i]=-1;double cell=cs*1.25;
   for(int i=0;i<n;i++){int u=(int)((x[i]+W*.4)/cell),z=(int)((y[i]+H*.1)/cell);if(u<0)u=0;if(z<0)z=0;if(u>=gx)u=gx-1;if(z>=gy)z=gy-1;nx[i]=head[z*gx+u];head[z*gx+u]=i;}
   for(int i=0;i<n;i++){nn[i]=0;int u=(int)((x[i]+W*.4)/cell),z=(int)((y[i]+H*.1)/cell);
    for(int p=u-1;p<=u+1;p++)for(int r=z-1;r<=z+1;r++)if(p>=0&&r>=0&&p<gx&&r<gy)for(int j=head[r*gx+p];j>=0;j=nx[j])if(j>i){
      double d=(tn[i]+tn[j])/2;double dx=x[i]-x[j],dy=y[i]-y[j];if(dx*dx+dy*dy>1.5*d*d)continue;
      if(hypot(x0[i]-x0[j],y0[i]-y0[j])<2.2*d)continue;if(nn[i]<64)nbr[i*64+nn[i]++]=j;}}}
  for(int i=0;i<n;i++)for(int k=0;k<nn[i];k++){int j=nbr[i*64+k];double dx=x[i]-x[j],dy=y[i]-y[j],r=hypot(dx,dy),d=(tn[i]+tn[j])/2;if(r<d&&r>1e-9){double F=kc0*(d-r)+0.1*sqrt(kc0*fmin(M[i],M[j]))*fmax(0,-((vx[i]-vx[j])*dx+(vy[i]-vy[j])*dy)/r);fx[i]+=F*dx/r;fy[i]+=F*dy/r;fx[j]-=F*dx/r;fy[j]-=F*dy/r;}}
  Fb=0;Fp=0;
  for(int i=0;i<n;i++){double h=tn[i]/2;
   if(y[i]-h<-hm){double F=kc0*(h-hm-y[i])-0.3*sqrt(kc0*M[i])*vy[i];if(F>0){fy[i]+=F;Fb+=F;double mu=0.3*F;fx[i]-=mu*tanh(vx[i]/0.2);}}
   double dx=x[i]-px,dy=y[i]-py,r=hypot(dx,dy);if(r<R+h){double F=kc0*(R+h-r)-0.3*sqrt(kc0*M[i])*((vy[i]-pv)*dy+vx[i]*dx)/r;if(F>0){fx[i]+=F*dx/r;fy[i]+=F*dy/r;Fp+=-F*dy/r;}}}
  Fbf+=(Fb-Fbf)*dt/tau;Fpf+=(Fp-Fpf)*dt/tau;if(Fbf>pkb)pkb=Fbf;if(Fpf>pkp)pkp=Fpf;
  sFb+=Fb;sFp+=Fp;cnt++;
  if(s%every==0&&fr<=nf){float h[6]={(float)(s*dt),(float)py,(float)pv,(float)(sFp/cnt),(float)(sFb/cnt),0};fwrite(h,4,6,o);for(int i=0;i<n;i++){float z[2]={(float)x[i],(float)y[i]};fwrite(z,4,2,o);}sFb=sFp=0;cnt=0;fr++;}
  for(int i=0;i<n;i++){vx[i]=(vx[i]+dt*fx[i]/M[i])*(1-dt*200);vy[i]=(vy[i]+dt*fy[i]/M[i])*(1-dt*200);w[i]=(w[i]+dt*mz[i]/J[i])*(1-dt*2000);x[i]+=dt*vx[i];y[i]+=dt*vy[i];q[i]+=dt*w[i];}
  pv+=dt*Fp/mp;py+=dt*pv;if(py<minpy)minpy=py;if(!(fabs(py)<10)||!(pkb<1e12)){printf("BLOWUP at %d\n",s);break;}
  if(pv>0&&!tr)tr=s*dt+0.5e-3;if(tr>0&&s*dt>tr)break;
 }
 fseek(o,12,0);fwrite(&fr,4,1,o);fclose(o);
 printf("{\"dt\":%g,\"steps\":%d,\"mass\":%.4f,\"peakB\":%.1f,\"peakP\":%.1f,\"intr\":%.3f,\"E0\":%.1f,\"vend\":%.2f}\n",dt,steps,mass,pkb,pkp,(pyi-minpy)*1e3,0.5*mp*v0*v0,pv);
}
