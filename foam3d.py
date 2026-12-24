"""三维开孔泡沫铝：Voronoi 骨架 + 杆径梯度。输出 STL，并用体素法量出分段孔隙率。"""
import numpy as np, struct
from scipy.spatial import Voronoi, cKDTree
B=np.array([60.,30.,18.]); D=4.4   # mm
rng=np.random.default_rng(3)
n=int(B.prod()/(D**3*.62)); P=rng.random((n,3))*B
def mirror(P): return np.vstack([P]+[np.where(np.arange(3)==a,2*s*B[a]-P,P) for a in range(3) for s in(0,1)])
for _ in range(10):
    V=Voronoi(mirror(P)); P=np.array([V.vertices[V.regions[V.point_region[i]]].mean(0) for i in range(n)])
P=np.clip(P+rng.normal(0,D*.06,P.shape),.3,B-.3); V=Voronoi(mirror(P))
E=set()
for (i,j),r in zip(V.ridge_points,V.ridge_vertices):
    if i<n or j<n:
        for a,b in zip(r,r[1:]+r[:1]): E.add((min(a,b),max(a,b)))
X=np.clip(V.vertices,0,B); use=sorted({k for e in E for k in e}); mp={k:i for i,k in enumerate(use)}; X=X[use]
E=np.array([(mp[a],mp[b]) for a,b in E]); 
t=cKDTree(X); lab=np.arange(len(X))                       # 合并过近的节点
for a,b in sorted(t.query_pairs(.35)): lab[lab==lab[b]]=lab[a]
u,inv=np.unique(lab,return_inverse=True); X=np.array([X[inv==i].mean(0) for i in range(len(u))]); E=np.unique(np.sort(inv[E],1),axis=0); E=E[E[:,0]!=E[:,1]]
A,C=X[E[:,0]],X[E[:,1]]; l=np.linalg.norm(C-A,axis=1); mid=(A+C)/2
G=np.stack(np.meshgrid(*[np.arange(.15,b,.3) for b in B],indexing='ij'),-1).reshape(-1,3)
def solid(r):                                              # 每个体素到杆的距离
    s=np.zeros(len(G),bool); tr=cKDTree(G)
    for a,c,rr,L in zip(A,C,r,l):
        idx=tr.query_ball_point((a+c)/2,L/2+rr+.05)
        g=G[idx]; d=c-a; q=np.clip(((g-a)@d)/(L*L),0,1); s[np.array(idx,int)[np.linalg.norm(g-a-q[:,None]*d,axis=1)<rr]]=True
    return s
def slab(s,k=8): return [float(1-s[(G[:,0]>=B[0]*i/k)&(G[:,0]<B[0]*(i+1)/k)].mean()) for i in range(k)]
def fit(target,it=7):                                      # 迭代调整杆径直到分段孔隙率吻合
    k=8; xc=(np.arange(k)+.5)/k; tg=np.array([target(x) for x in xc]); rc=np.full(k,.35)
    for _ in range(it):
        s=solid(np.interp(mid[:,0]/B[0],xc,rc)); e=np.array(slab(s)); rc*=((1-tg)/(1-e))**.55
    r=np.interp(mid[:,0]/B[0],xc,rc); s=solid(r); return r,slab(s),float(1-s.mean()),tg
def stl(fn,r):
    m=8; an=np.arange(m)*2*np.pi/m; T=[]
    d=(C-A)/l[:,None]; ref=np.where(abs(d[:,[2]])<.9,[[0,0,1.]],[[1.,0,0]]); u=np.cross(d,ref); u/=np.linalg.norm(u,axis=1)[:,None]; v=np.cross(d,u)
    ring=lambda P,R:P[:,None]+R[:,None,None]*(np.cos(an)[None,:,None]*u[:,None]+np.sin(an)[None,:,None]*v[:,None])
    ra,rc=ring(A-d*r[:,None]*.5,r),ring(C+d*r[:,None]*.5,r)
    for k in range(m):
        q=(k+1)%m; T+=[np.stack([ra[:,k],ra[:,q],rc[:,q]],1),np.stack([ra[:,k],rc[:,q],rc[:,k]],1),np.stack([A-d*r[:,None]*.5,ra[:,q],ra[:,k]],1),np.stack([C+d*r[:,None]*.5,rc[:,k],rc[:,q]],1)]
    T=np.concatenate(T).astype('<f4'); nm=np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]); nm/=np.linalg.norm(nm,axis=1)[:,None]+1e-12
    a=np.zeros(len(T),dtype=[('n','<f4',3),('v','<f4',(3,3)),('c','<u2')]); a['n']=nm; a['v']=T
    open(fn,'wb').write(b'\0'*80+struct.pack('<I',len(T))+a.tobytes()); return len(T)
rg,sg,mg,tg=fit(lambda x:.92-.24*x); ru,su,mu,_=fit(lambda x:.80)
print('cells',n,'struts',len(E)); print('梯度 目标',tg.round(3),'体素量出',np.round(sg,3),'平均',round(mg,3)); print('均质 平均',round(mu,3))
print('杆径 mm %.2f–%.2f'%(2*rg.min(),2*rg.max()),'STL 三角面',stl('models/gradient_foam_60x30x18mm.stl',rg))
