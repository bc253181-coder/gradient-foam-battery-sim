import numpy as np, json, time
from concurrent.futures import ProcessPoolExecutor
from thermal import solve
# 设计空间：等质量（平均孔隙率 0.80），eps = 0.80 + gx*(0.5-x) + gz*(z-0.5)；gx>0 表示沿气流变密，gz>0 表示贴电芯一侧更密
def field(gx,gz,e0=.8): return lambda X,Z:e0+gx*(.5-X)+gz*(Z-.5)
def one(p):
    gx,gz,md=p; r=solve(field(gx,gz),md)
    return [gx,gz,md]+[float(r[k]) for k in('Tav','Tmax','dT','dTs','dp','bal')]
if __name__=='__main__':
    t=time.time(); P=[]
    g=np.linspace(-.24,.24,25)
    for md in(.005,.007,.010):
        for a in g:
            for b in g:
                if abs(a)+abs(b)<=.2401: P.append((a,b,md))
    with ProcessPoolExecutor(12) as ex: R=np.array(list(ex.map(one,P,chunksize=8)))
    np.savetxt('results/sweep.csv',R[:,:8],delimiter=',',fmt='%.6g',header='gx,gz,mdot_kg_s,Tav_C,Tmax_C,dT_C,dT_surface_C,dp_Pa',comments='')
    print(len(P),'个算例，用时',round(time.time()-t,1),'s；能量守恒最大误差 W',abs(R[:,8]-15).max())
    for md in(.005,.007,.010):
        S=R[R[:,2]==md]; h=S[(abs(S[:,0])<1e-9)&(abs(S[:,1])<1e-9)][0]
        dT,dp,dm=100*(S[:,5]/h[5]-1),100*(S[:,7]/h[7]-1),S[:,4]-h[4]; q=(dT<-1e-9)&(dp<-1e-9)
        print(f'{md*1e3:.0f} g/s：{len(S)} 种里有 {q.sum()} 种温差和风阻都小于均质；温差最多 {dT[q].min():.2f}%，风阻最多 {dp[q].min():.1f}%，最高温度相差不超过 {abs(dm[q]).max():.3f} °C')
