"""Supplementary RGAD demonstration; no manuscript result depends on this UI."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from itertools import combinations
from scipy.linalg import solve_triangular
from scipy.stats import chi2
import rgad_extended as rg

def run_case(f=(2,1,.5,1,-.5), refs=(0,1,2), noise=.1, target=.5, amp=1., rho=0., calibration=0., adjusted=True, trap=True, seed=42):
    f=np.asarray(f,dtype=float).reshape(1,5); refs=tuple(sorted(refs)); rng=np.random.default_rng(seed)
    q,h=rg.rk4(f,np.zeros(4),amp=amp); qn,hn=rg.rk4(np.zeros(5),np.zeros(4),amp=amp)
    def all_samples(q,h):
        q0=np.column_stack([np.full(len(q),rg.forcing(0,amp)),rg.k*np.sqrt(h[:,:,0])]); return np.concatenate([q0[:,:,None],q],axis=2)
    q=all_samples(q,h); qn=all_samples(qn,hn)
    def error(shape,sd):
        e=rng.normal(0,sd,shape)
        for i in range(1,shape[-1]): e[...,i]=rho*e[...,i-1]+np.sqrt(1-rho*rho)*e[...,i]
        return e
    qm=q+f[:,2:,None]/1000+error(q.shape,rg.sq); hm=h+error(h.shape,rg.sh); refq=q+error(q.shape,noise/1000)+rng.normal(0,calibration/1000,(1,3,1))
    def residual(q,h,refs,refq): return rg.trap_data(q,h,refs,refq) if trap else rg.data(q[:,:,1:],h,refs,refq[:,:,1:])
    def model(rr): return rg.design(rr,noise,hn[0],rho=rho if adjusted else 0.,cal=calibration if adjusted else 0.,trap=trap)
    H,S=model(refs); y,G=residual(qm,hm,refs,refq); J,L,HW=rg.info(H,G[0],S); ev=np.linalg.eigvalsh(J); rank=int(np.sum(ev>max(ev)*1e-10)); c=chi2.ppf(.95,5)
    pdr=target**2*ev[0]/c if rank==5 else 0.; radius=np.sqrt(c/ev[0]) if rank==5 else np.inf
    est=sd=None
    if rank==5:
        X=np.column_stack([HW,solve_triangular(L,G[0],lower=True)]); Y=solve_triangular(L,y[0],lower=True); scale=np.linalg.norm(X,axis=0); X=X/scale; est=(np.linalg.lstsq(X,Y,rcond=None)[0]/scale)[:5]; V=np.linalg.pinv(X.T@X)[:5,:5]/np.outer(scale[:5],scale[:5]); sd=np.sqrt(np.maximum(np.diag(V),0))
    designs=[]
    for n in range(4):
        for rr in combinations(range(3),n):
            HH,SS=model(rr); _,GG=residual(qn,hn,rr,qn); JJ,*_=rg.info(HH,GG[0],SS); ee=np.linalg.eigvalsh(JJ); rank0=int(sum(ee>max(ee)*1e-10)); score=target**2*ee[0]/c if rank0==5 else 0.; designs.append(dict(reference=''.join('IMO'[i] for i in rr) or 'None',count=n,rank=rank0,PDR=score))
    designs=pd.DataFrame(designs); feasible=designs[designs.PDR>=1].sort_values(['count','PDR'],ascending=[True,False]); recommendation=None if feasible.empty else feasible.iloc[0].reference
    return dict(f=f[0],h=h[0],estimate=est,sd=sd,rank=rank,pdr=pdr,radius=radius,eigenvalues=ev,designs=designs,recommendation=recommendation)

def launch():
    import ipywidgets as w
    from IPython.display import display
    def show(leak1,leak2,bias1,bias2,bias3,inlet,middle,outlet,noise,target,amp,rho,calibration,adjusted,trap,seed):
        r=run_case([leak1,leak2,bias1,bias2,bias3],tuple(i for i,b in enumerate([inlet,middle,outlet]) if b),noise,target,amp,rho,calibration,adjusted,trap,seed)
        print(f"Rank {r['rank']}/5 | PDR {r['pdr']:.4g} | predicted radius {r['radius']:.4g} L/s")
        print('Nominal design recommendation (fewest references, PDR tie-break):',r['recommendation'] or 'No feasible candidate')
        print('Conditional predictions, not empirical coverage or plant guarantees.')
        plt.figure(figsize=(9,3)); plt.plot(r['h'][0],label='Tank 1');plt.plot(r['h'][1],label='Tank 2');plt.xlabel('Time (s)');plt.ylabel('Level (m)');plt.legend();plt.show()
        if r['estimate'] is not None:
            labels=['Leak 1','Leak 2','Inlet bias','Middle bias','Outlet bias']; x=np.arange(5); plt.figure(figsize=(9,3));plt.bar(x-.18,r['f'],.36,label='Injected');plt.bar(x+.18,r['estimate'],.36,yerr=np.sqrt(chi2.ppf(.95,5))*r['sd'],label='Estimated; joint ellipsoid coordinate projections',capsize=3);plt.xticks(x,labels);plt.ylabel('L/s');plt.legend();plt.show()
        else: print('No unique joint fault estimate.')
        display(r['designs'].round(4)); print('The recommendation uses a fault-free nominal design trajectory, not the injected true faults.')
    slider=lambda lo,hi,step,val:w.FloatSlider(min=lo,max=hi,step=step,value=val,continuous_update=False)
    w.interact_manual(show,leak1=slider(0,3,.1,2),leak2=slider(0,3,.1,1),bias1=slider(-2,2,.1,.5),bias2=slider(-2,2,.1,1),bias3=slider(-2,2,.1,-.5),inlet=True,middle=True,outlet=True,noise=slider(.025,.5,.025,.1),target=slider(.05,1.5,.05,.5),amp=slider(.5,1.5,.1,1),rho=slider(0,.8,.1,0),calibration=slider(0,.2,.01,0),adjusted=True,trap=True,seed=w.IntText(value=42));
