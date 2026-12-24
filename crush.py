"""二维 Voronoi 泡沫建网格、按等质量分配壁厚，并调用 crush.c 编译出的求解器。"""
import numpy as np, subprocess, json, struct, os, sys
from scipy.spatial import Voronoi
EXE=os.path.join('.','crush.exe' if os.name=='nt' else 'crush')
W,H,D=.120,.036,.0042
def mesh(seed=7,sub=.0010):
    rng=np.random.default_rng(seed); n=int(W*H/(D*D*.87))
    P=rng.random((n,2))*[W,H]
    for _ in range(12):                                  # Lloyd 松弛 + 镜像边界
        Q=np.vstack([P,P*[-1,1],P*[1,-1],[2*W,0]+P*[-1,1],[0,2*H]+P*[1,-1]]); V=Voronoi(Q)
        P=np.array([V.vertices[V.regions[V.point_region[i]]].mean(0) for i in range(n)])+rng.normal(0,D*.012,(n,2))
    P=P+rng.normal(0,D*.07,P.shape); P=np.clip(P,[D*.2]*2,[W-D*.2,H-D*.2])
    Q=np.vstack([P,P*[-1,1],P*[1,-1],[2*W,0]+P*[-1,1],[0,2*H]+P*[1,-1]]); V=Voronoi(Q)
    X=V.vertices; key={}; pts=[]; E=set()
    def vid(k):
        p=np.clip(X[k],[0,0],[W,H]); q=(round(p[0]/1e-3),round(p[1]/1e-3))     # 合并过短的边
        for dx in(0,-1,1):
            for dy in(0,-1,1):
                r=(q[0]+dx,q[1]+dy)
                if r in key and np.hypot(*(pts[key[r]]-p))<1.1e-3: return key[r]
        key[q]=len(pts); pts.append(p); return key[q]
    for (i,j),rv in zip(V.ridge_points,V.ridge_vertices):
        if -1 in rv: continue
        if i<n or j<n:
            a,b=vid(rv[0]),vid(rv[1])
            if a!=b: E.add((min(a,b),max(a,b)))
    pts=list(pts); el=[]
    for a,b in sorted(E):
        A,B=pts[a],pts[b]; k=max(1,int(round(np.hypot(*(B-A))/sub))); pr=a
        for s in range(1,k):
            pts.append(A+(B-A)*s/k); el.append((pr,len(pts)-1)); pr=len(pts)-1
        el.append((pr,b))
    return np.array(pts),np.array(el)
def thick(pts,el,rho):
    """rho(h) 目标相对密度，h=0 底部(电芯侧) 1 顶部(受撞侧)"""
    mid=(pts[el[:,0]]+pts[el[:,1]])/2; l=np.hypot(*(pts[el[:,1]]-pts[el[:,0]]).T); h=mid[:,1]/H
    r=rho(h); lam=l.sum()/(W*H); t=r/lam; t*=(.20*W*H)/(t*l).sum()      # 总质量严格相等
    return t
def run(name,pts,el,t,R,m,v0,tend,nf=150):
    with open(name+'.in','w') as f:
        f.write(f'{len(pts)} {len(el)} {W} {H}\n'); np.savetxt(f,pts,'%.8g'); 
        for (a,b),q in zip(el,t): f.write(f'{a} {b} {q:.8g}\n')
    o=subprocess.run([EXE,name+'.in',name+'.bin',str(R),str(m),str(v0),str(tend),str(nf)],capture_output=True,text=True).stdout
    return json.loads(o) if o.startswith('{') else o
def load(name):
    b=open(name+'.bin','rb').read(); n,m,nf,fr=struct.unpack('4i',b[:16]); a=np.frombuffer(b,'f4',offset=16)[:fr*(6+2*n)].reshape(fr,-1); return a[:,:6],a[:,6:].reshape(fr,n,2)
CASES=dict(uni=lambda h:.2+0*h, soft=lambda h:.32-.24*h, hard=lambda h:.08+.24*h)   # soft=软侧迎撞  hard=硬侧迎撞
