"""Independent two-tank replication; run with numpy/scipy. Outputs CSVs beside script."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
from pathlib import Path
import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.stats import chi2
import csv,itertools
import pandas as pd
from scipy.linalg import toeplitz
ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(20261213)
N=2000; T=400; w=10; m=T//w; nt=T+1
A=np.array([2.,2.5]); k=np.array([.015,.015]); sq=sh=1e-4
c=chi2.ppf(.95,5); delta=.5
# Independent specified forcing, not reconstructed original experiment.
t=np.arange(1,T+1); inlet=.016+.003*np.sin(2*np.pi*t/130)+.0015*np.sin(2*np.pi*t/47)
def plant(f,g):
    f=np.atleast_2d(f); g=np.atleast_2d(g); n=len(f)
    a=A+g[:,:2]/1000; kk=k+g[:,2:]/1000
    h=np.empty((n,2,nt)); q=np.empty((n,3,T)); h[:,:,0]=[1.1,1.0]
    for i in range(T):
        q[:,0,i]=inlet[i]
        for j in range(2):
            # implicit Euler: a(h_new-h_old)=q_in-k sqrt(h_new)-leak
            rhs=h[:,j,i]+(q[:,j,i]-f[:,j]/1000)/a[:,j]
            z=kk[:,j]/a[:,j]; root=2*rhs/(np.sqrt(z*z+4*rhs)+z)
            h[:,j,i+1]=root**2; q[:,j+1,i]=kk[:,j]*root
    return q,h

def data(q,h,refs,refq):
    n=len(q); mean=lambda x:x.reshape(n,m,w).mean(-1)
    dh=(h[:,:,w::w]-h[:,:,:-1:w])/w
    roots=np.sqrt(h[:,:,1:]).reshape(n,2,m,w).mean(-1)
    y=np.stack([mean(q[:,0]-q[:,1])-A[0]*dh[:,0],mean(q[:,1]-q[:,2])-A[1]*dh[:,1],mean(q[:,1])-k[0]*roots[:,0],mean(q[:,2])-k[1]*roots[:,1]]+[mean(q[:,j]-refq[:,j]) for j in refs],axis=-1)*1000
    p=4+len(refs); G=np.zeros((n,m,p,4)); G[:,:,0,0]=dh[:,0];G[:,:,1,1]=dh[:,1];G[:,:,2,2]=roots[:,0];G[:,:,3,3]=roots[:,1]
    return y.reshape(n,-1),G.reshape(n,-1,4)

def design(refs,s,hn,rho=0.,cal=0.,trap=False):
    p=4+len(refs); H0=np.array([[1,0,1,-1,0],[0,1,0,1,-1],[0,0,0,1,0],[0,0,0,0,1]]+ [list(np.eye(5)[j+2]) for j in refs]); H=np.tile(H0,(m,1))
    B=np.zeros((m*p,nt*(5+len(refs))))
    for j in range(m):
        ix=np.arange(j*w+(0 if trap else 1),(j+1)*w+1); r=j*p; weights=np.ones(len(ix))/w
        if trap: weights[[0,-1]]*=.5
        for row,stream,sign in [(0,0,1),(0,1,-1),(1,1,1),(1,2,-1),(2,1,1),(3,2,1)]: B[r+row,stream*nt+ix]=sign*weights
        for l in range(2):
            B[r+l,(3+l)*nt+j*w]=A[l]/w; B[r+l,(3+l)*nt+(j+1)*w]=-A[l]/w
            B[r+2+l,(3+l)*nt+ix]=-k[l]*weights/(2*np.sqrt(hn[l,ix]))
        for l,stream in enumerate(refs):
            B[r+4+l,stream*nt+ix]=weights; B[r+4+l,(5+l)*nt+ix]=-weights
    B*=1000*np.repeat([sq]*3+[sh]*2+[s/1000]*len(refs),nt)
    if rho:
        R=cholesky(toeplitz(rho**np.arange(nt)),lower=True)
        B=np.concatenate([B[:,j*nt:(j+1)*nt]@R for j in range(5+len(refs))],axis=1)
    S=B@B.T
    if cal:
        C=np.zeros((m*p,len(refs)))
        for j in range(len(refs)): C[4+j::p,j]=-1
        S+=cal**2*(C@C.T)
    return H,S

def info(H,G,S):
    L=cholesky(S,lower=True); hw=solve_triangular(L,H,lower=True); gw=solve_triangular(L,G,lower=True); u,sv,_=np.linalg.svd(gw,full_matrices=False); u=u[:,sv>sv[0]*1e-10]; hp=hw-u@(u.T@hw); J=hp.T@hp; return J,L,hw

def metrics(J):
    e=np.linalg.eigvalsh(J); rank=int(sum(e>max(e)*1e-10)); return (rank,delta**2*e[0]/c if rank==5 else 0.,sum(1/e) if rank==5 else np.inf,sum(np.log(e)) if rank==5 else -np.inf)

def write(name,rows):
    with open(ROOT/name,'w',newline='') as f: wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)

# A separate continuous-time integrator: RK4 with subsecond steps.
def forcing(t,amp=1.): return .016+amp*(.003*np.sin(2*np.pi*t/130)+.0015*np.sin(2*np.pi*t/47))
def rk4(f,g,amp=1.,sub=4):
    f=np.atleast_2d(f); g=np.atleast_2d(g); n=len(f); a=A+g[:,:2]/1000; kk=k+g[:,2:]/1000
    h=np.empty((n,2,nt)); h[:,:,0]=[1.1,1.0]; z=h[:,:,0].copy(); dt=1/sub
    def rhs(t,z):
        q=kk*np.sqrt(z); return (np.column_stack([np.broadcast_to(forcing(t,amp),(n,)),q[:,0]])-q-f[:,:2]/1000)/a
    for i in range(T):
        for j in range(sub):
            t=i+j*dt; b1=rhs(t,z); b2=rhs(t+dt/2,z+dt*b1/2); b3=rhs(t+dt/2,z+dt*b2/2); b4=rhs(t+dt,z+dt*b3); z=z+dt*(b1+2*b2+2*b3+b4)/6
        h[:,:,i+1]=z
    q=np.concatenate([np.broadcast_to(forcing(np.arange(1,T+1),amp),(n,1,T)),kk[:,:,None]*np.sqrt(h[:,:,1:])],axis=1)
    return q,h

def fit(H,S,y,G,f):
    L=cholesky(S,lower=True); HW=solve_triangular(L,H,lower=True); n=len(y)
    Y=solve_triangular(L,y.T,lower=True).T; GW=solve_triangular(L,G.transpose(1,0,2).reshape(len(H),-1),lower=True).reshape(len(H),n,4).transpose(1,0,2)
    X=np.concatenate([np.broadcast_to(HW,(n,*HW.shape)),GW],axis=2); scale=np.linalg.norm(X,axis=1); X=X/scale[:,None,:]; normal=X.transpose(0,2,1)@X; rhs=np.einsum('nri,nr->ni',X,Y); est=np.linalg.solve(normal,rhs[:,:,None])[:,:,0]/scale
    V=np.linalg.inv(normal)[:,:5,:5]/(scale[:,:5,None]*scale[:,None,:5]); err=est[:,:5]-f; norm=np.linalg.norm(err,axis=1); mah=np.einsum('ni,nij,nj->n',err,np.linalg.inv(V),err)
    return dict(N=n,coverage=np.mean(mah<=c),success=np.mean(norm<=delta),RMSE=np.sqrt(np.mean(err**2)),q95=np.quantile(norm,.95),median_radius=np.median(np.sqrt(c*np.linalg.eigvalsh(V)[:,-1])),max_bias=np.max(abs(err.mean(0))))

def noise(shape,sd,rho):
    e=rng.normal(0,sd,shape)
    if rho:
        for t in range(1,shape[-1]): e[...,t]=rho*e[...,t-1]+np.sqrt(1-rho*rho)*e[...,t]
    return e

def draw(n): return np.column_stack([rng.uniform(0,2,(n,2)),rng.uniform(-1,1,(n,3))]),rng.uniform(-1,1,(n,4))*[100,125,.75,.75]

def main():
    f,g=draw(N); q,h=rk4(f,g); q2,h2=rk4(f[:20],g[:20],sub=8); print('RK4 convergence max height difference',np.max(abs(h[:20]-h2)),flush=True)
    qn,hn=rk4(np.zeros(5),np.zeros(4)); rows=[]
    for scenario,rho,cal in [('independent',0.,0.),('AR1',.6,0.),('calibration_0.02',0.,.02),('calibration_0.10',0.,.10),('combined',.6,.10)]:
        qm=q+f[:,2:,None]/1000+noise(q.shape,sq,rho); hm=h+noise(h.shape,sh,rho); refq=q+noise(q.shape,sq,rho)+rng.normal(0,cal/1000,(N,3,1))
        for refs in [(0,),(0,1),(0,2),(0,1,2)]:
            y,G=data(qm,hm,refs,refq)
            for mode in (['nominal'] if scenario=='independent' else ['nominal','matched']):
                H,S=design(refs,.1,hn[0],rho=rho if mode=='matched' else 0.,cal=cal if mode=='matched' else 0.)
                rows.append(dict(scenario=scenario,config=''.join('IMO'[i] for i in refs),weight=mode,**fit(H,S,y,G,f)))
        print(scenario,'done',flush=True)
    pd.DataFrame(rows).to_csv(ROOT/'rgad_extended_mc.csv',index=False)
    trainf,traing=draw(60); testf,testg=draw(120); result=[]
    for split,ff,gg in [('train',trainf,traing),('test',testf,testg)]:
        amps=rng.uniform(.5,1.5,len(ff))
        for i in range(len(ff)):
            qx,hx=rk4(ff[i],gg[i],amp=amps[i]);
            for refs in [(0,1),(0,2)]:
                H,S=design(refs,.1,hx[0]); _,G=data(qx,hx,refs,qx); J,*_=info(H,G[0],S); result.append(dict(split=split,scenario=i,amplitude=amps[i],config=''.join('IMO'[j] for j in refs),PDR=delta**2*np.linalg.eigvalsh(J)[0]/c))
        print(split,'done',flush=True)
    pd.DataFrame(result).to_csv(ROOT/'rgad_robust_grid.csv',index=False)
    print(pd.DataFrame(rows).query("config=='IMO'").to_string(index=False)); print(pd.DataFrame(result).groupby(['split','config']).PDR.agg(['min','median','max']))
def trap_data(q,h,refs,refq):
    n=len(q)
    def mean(x): return ((x[:,:-1]+x[:,1:])/2).reshape(n,m,w).mean(-1)
    dh=(h[:,:,w::w]-h[:,:,:-1:w])/w
    roots=np.stack([mean(np.sqrt(h[:,j])) for j in range(2)],axis=1)
    y=np.stack([mean(q[:,0]-q[:,1])-A[0]*dh[:,0],mean(q[:,1]-q[:,2])-A[1]*dh[:,1],mean(q[:,1])-k[0]*roots[:,0],mean(q[:,2])-k[1]*roots[:,1]]+[mean(q[:,j]-refq[:,j]) for j in refs],axis=-1)*1000
    p=4+len(refs); G=np.zeros((n,m,p,4)); G[:,:,0,0]=dh[:,0]; G[:,:,1,1]=dh[:,1]; G[:,:,2,2]=roots[:,0]; G[:,:,3,3]=roots[:,1]
    return y.reshape(n,-1),G.reshape(n,-1,4)

def quadrature_test():
    global rng
    rng=np.random.default_rng(20261214)
    f,g=draw(N); q,h=rk4(f,g); qn,hn=rk4(np.zeros(5),np.zeros(4)); kk=k+g[:,2:]/1000
    q0=np.column_stack([np.full(N,forcing(0)),kk*np.sqrt(h[:,:,0])]); q=np.concatenate([q0[:,:,None],q],axis=2)
    qm=q+f[:,2:,None]/1000+noise(q.shape,sq,0.); hm=h+noise(h.shape,sh,0.); refq=q+noise(q.shape,sq,0.)
    rows=[]
    for refs in [(0,),(0,1),(0,2),(0,1,2)]:
        for trap in [False,True]:
            y,G=trap_data(qm,hm,refs,refq) if trap else data(qm[:,:,1:],hm,refs,refq[:,:,1:]); H,S=design(refs,.1,hn[0],trap=trap)
            rows.append(dict(config=''.join('IMO'[i] for i in refs),quadrature='trapezoid' if trap else 'right',**fit(H,S,y,G,f)))
    df=pd.DataFrame(rows); df.to_csv(ROOT/'rgad_quadrature.csv',index=False); print(df.to_string(index=False))
if __name__=='__main__':
    main(); quadrature_test()
