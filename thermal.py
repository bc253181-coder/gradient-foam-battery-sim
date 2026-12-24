"""梯度泡沫铝风冷散热：二维双温度（固/气）有限体积模型
几何取自 Wang et al., Appl. Sci. 2022, 12(9), 4628：20Ah 软包电芯，两侧各 1mm 铝板 + 6mm 泡沫铝 + 1mm 铝板
气流沿 160 mm 方向；按对称取半个电芯 + 一侧散热器。"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
L,W=0.160,0.227; Hf=0.006; tp=0.001
KS,KF,CP,RHO,MU,PR=202.4,0.027,1006.43,1.24,1.81e-5,0.71
KBX,KBZ=18.4,0.34; TIN=26.85; DP=0.0254/10

def props(eps,u):
    s=1-eps; g=1-np.exp(-s/0.04)
    df=DP*1.18*np.sqrt(s/(3*np.pi))/g                    # Calmidi 骨架直径
    a=3*np.pi*df*g/(0.59*DP)**2                          # 比表面积
    Re=RHO*u*df*g/(eps*MU)
    h=0.52*np.sqrt(np.maximum(Re,1e-9))*PR**0.37*KF/df   # Calmidi & Mahajan 2000
    A=0.35                                               # Bhattacharya 2002
    kse=A*s*KS
    kfe=eps*KF+0.06*RHO*CP*u*np.sqrt(1e-7)/1.0           # 含弥散
    return a*h,kse,kfe
def ergun(eps):
    return 150*(1-eps)**2/(DP**2*eps**3), 3.5*(1-eps)/(DP*eps**3)
def velocity(eps,ubar):
    """每个 x 截面上各层压力梯度相同，按阻力重新分配风量。eps:(nz,nx)"""
    C1,C2=ergun(eps); a=0.5*RHO*C2; b=MU*C1
    lo=np.zeros(eps.shape[1]); hi=np.full(eps.shape[1],1e6)
    for _ in range(60):
        g=(lo+hi)/2; u=(-b+np.sqrt(b*b+4*a*g))/(2*a); m=u.mean(0)
        lo=np.where(m<ubar,g,lo); hi=np.where(m<ubar,hi,g)
    return u,g
def solve(epsfun,mdot,Q=30.0,tb=0.008,nx=80,nf=12,foam=True,full=False):
    dx=L/nx; x=(np.arange(nx)+.5)/nx; z=(np.arange(nf)+.5)/nf   # z=0 靠电芯
    nb,npl=6,2
    dz=np.r_[np.full(nb,tb/2/nb),np.full(npl,tp/npl),np.full(nf,Hf/nf),np.full(npl,tp/npl)]
    nz=len(dz); f0=nb+npl; f1=f0+nf
    kx=np.zeros((nz,nx)); kz=np.zeros((nz,nx)); kx[:nb]=KBX; kz[:nb]=KBZ; kx[nb:]=KS; kz[nb:]=KS
    ubar=mdot/RHO/(2*Hf*W)
    if foam:
        X,Z=np.meshgrid(x,z); eps=epsfun(X,Z)
        u,g=velocity(eps,ubar); dp=float((g*dx).sum())
        hv,kse,kfe=props(eps,u)
        kx[f0:f1]=kse; kz[f0:f1]=kse
    n=nz*nx; nT=n+nf*nx
    I=lambda k,i:k*nx+i
    r=[];c=[];v=[];b=np.zeros(nT)
    def add(i,j,val): r.append(np.ravel(i));c.append(np.ravel(j));v.append(np.ravel(np.broadcast_to(val,np.shape(i))))
    K,Ii=np.meshgrid(np.arange(nz),np.arange(nx),indexing='ij')
    act=np.ones(nz,bool)
    # x 向导热
    Gx=2/(1/kx[:,1:]+1/kx[:,:-1])*dz[:,None]/dx
    P,E=I(K[:,:-1],Ii[:,:-1]),I(K[:,1:],Ii[:,1:])
    add(P,P,Gx);add(P,E,-Gx);add(E,E,Gx);add(E,P,-Gx)
    Rz=0.5*dz[:-1,None]/kz[:-1]+0.5*dz[1:,None]/kz[1:]; Gz=dx/Rz
    P,E=I(K[:-1],Ii[:-1]),I(K[1:],Ii[1:])
    add(P,P,Gz);add(P,E,-Gz);add(E,E,Gz);add(E,P,-Gz)
    q=Q/2/(L*W*tb/2)                               # W/m3
    b[I(K[:nb],Ii[:nb]).ravel()]+=(q*dz[:nb,None]*dx*np.ones((nb,nx))).ravel()
    KF_,If=np.meshgrid(np.arange(nf),np.arange(nx),indexing='ij')
    F=n+KF_*nx+If; S=I(KF_+f0,If); dzf=Hf/nf
    H=hv*dzf*dx
    add(S,S,H);add(S,F,-H);add(F,F,H);add(F,S,-H)
    # 对流：上风格式。u 取在单元出口面；层间风量重新分配由连续性方程给出竖向流量 V，保证每个单元质量守恒
    M=RHO*u*CP*dzf; Min=np.c_[np.full((nf,1),M[:,0].mean()),M[:,:-1]]
    V=np.cumsum(Min-M,axis=0)[:-1]                   # 第 k 层流向第 k+1 层
    add(F,F,Min); add(F[:,1:],F[:,:-1],-Min[:,1:]); b[F[:,0]]+=Min[:,0]*TIN
    up,dn=np.maximum(V,0),np.maximum(-V,0)
    add(F[1:],F[1:],up); add(F[1:],F[:-1],-up); add(F[:-1],F[:-1],dn); add(F[:-1],F[1:],-dn)
    Gf=dx/(0.5*dzf/kfe[:-1]+0.5*dzf/kfe[1:])
    add(F[:-1],F[:-1],Gf);add(F[:-1],F[1:],-Gf);add(F[1:],F[1:],Gf);add(F[1:],F[:-1],-Gf)
    A=sp.csr_matrix((np.concatenate(v),(np.concatenate(r),np.concatenate(c))),shape=(nT,nT))
    T=spla.spsolve(A.tocsc(),b); Ts=T[:n].reshape(nz,nx); Tf=T[n:].reshape(nf,nx)
    B=Ts[:nb]; out=dict(Tav=B.mean(),Tmax=B.max(),Tmin=B.min(),dT=B.max()-B.min(),dp=dp,
        Tsurf=Ts[nb-1].mean(),dTs=Ts[nb-1].max()-Ts[nb-1].min(),
        bal=((M[:,-1]*Tf[:,-1]).sum()-Min[:,0].sum()*TIN)*W)
    if full: out.update(Ts=Ts,Tf=Tf,dz=dz,eps=eps,u=u,x=x,nb=nb,f0=f0,f1=f1)
    return out
homo=lambda e:(lambda X,Z:np.full_like(X,e))
def alongx(a,b,m=1.0): return lambda X,Z:a+(b-a)*X**m
def alongz(a,b,m=1.0): return lambda X,Z:a+(b-a)*Z**m
def empty(mdot,Q=30.,tb=.008,nx=160,nf=40):
    """无泡沫：层流（Re≈1700）平行平板通道，抛物线流速 + 固体共轭导热，直接求解"""
    dx=L/nx; nb,npl=6,2; dz=np.r_[np.full(nb,tb/2/nb),np.full(npl,tp/npl),np.full(nf,Hf/nf),np.full(npl,tp/npl)]; nz=len(dz); f0=nb+npl; f1=f0+nf
    kx=np.full((nz,nx),KS); kz=kx.copy(); kx[:nb]=KBX; kz[:nb]=KBZ; kx[f0:f1]=KF; kz[f0:f1]=KF
    ub=mdot/RHO/(2*Hf*W); z=(np.arange(nf)+.5)/nf; u=6*ub*z*(1-z); u*=ub/u.mean()
    n=nz*nx; id=np.arange(n).reshape(nz,nx); r=[];c=[];v=[];b=np.zeros(n)
    def add(i,j,x): r.append(i.ravel());c.append(j.ravel());v.append(np.broadcast_to(x,i.shape).ravel())
    G=2/(1/kx[:,1:]+1/kx[:,:-1])*dz[:,None]/dx; P,E=id[:,:-1],id[:,1:]; add(P,P,G);add(P,E,-G);add(E,E,G);add(E,P,-G)
    G=dx/(.5*dz[:-1,None]/kz[:-1]+.5*dz[1:,None]/kz[1:]); P,E=id[:-1],id[1:]; add(P,P,G);add(P,E,-G);add(E,E,G);add(E,P,-G)
    M=(RHO*CP*u*Hf/nf)[:,None]; F=id[f0:f1]; add(F,F,M); add(F[:,1:],F[:,:-1],-M); b[F[:,0]]+=M[:,0]*TIN
    b[id[:nb].ravel()]+=np.repeat(Q/2/(L*W*tb/2)*dz[:nb]*dx,nx)
    T=spla.spsolve(sp.csr_matrix((np.concatenate(v),(np.concatenate(r),np.concatenate(c)))).tocsc(),b).reshape(nz,nx); B=T[:nb]
    Re=RHO*ub*2*Hf/MU
    return dict(Re=Re,Tav=B.mean(),Tmax=B.max(),Tmin=B.min(),dT=B.max()-B.min(),dp=96/Re*L/(2*Hf)*.5*RHO*ub**2,prof=B[0],bal=(M[:,0]*(T[f0:f1,-1]-TIN)).sum()*W)
# Z=0 贴电芯，Z=1 是外侧
CASES=dict(均质=homo(.8),外密内疏=alongz(.92,.68),外疏内密=alongz(.68,.92),沿气流变密=alongx(.92,.68))
if __name__=='__main__':
    pick=lambda r:{k:round(float(r[k]),2) for k in('Tav','Tmax','dT','dp')}
    print('对照论文（10 PPI，孔隙率 0.918，7 g/s）  论文: Tav 31.82  Tmax 33.32  dT 3.62  dp 61.49')
    print('  本模型',pick(solve(homo(.918),.007,nx=160)))
    print('  网格加密后 Tmax',round(float(solve(homo(.918),.007,nx=320,nf=24)['Tmax']),3))
    print('平均孔隙率 0.80，7 g/s'); print('  空风道',pick(empty(.007)))
    for k,f in CASES.items(): print('  '+k,pick(solve(f,.007,nx=160)))
