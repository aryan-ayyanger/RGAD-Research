"""Independent two-tank replication; run with numpy/scipy. Outputs CSVs beside script."""
from pathlib import Path
import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.stats import chi2
import csv,itertools
ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(20261212)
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

def design(refs,s,hn):
    p=4+len(refs); H0=np.array([[1,0,1,-1,0],[0,1,0,1,-1],[0,0,0,1,0],[0,0,0,0,1]]+ [list(np.eye(5)[j+2]) for j in refs]); H=np.tile(H0,(m,1))
    B=np.zeros((m*p,nt*(5+len(refs))))
    for j in range(m):
        ix=np.arange(j*w+1,(j+1)*w+1); r=j*p
        for row,stream,sign in [(0,0,1),(0,1,-1),(1,1,1),(1,2,-1),(2,1,1),(3,2,1)]: B[r+row,stream*nt+ix]=sign/w
        for l in range(2):
            B[r+l,(3+l)*nt+j*w]=A[l]/w; B[r+l,(3+l)*nt+(j+1)*w]=-A[l]/w
            B[r+2+l,(3+l)*nt+ix]=-k[l]/(2*w*np.sqrt(hn[l,ix]))
        for l,stream in enumerate(refs):
            B[r+4+l,stream*nt+ix]=1/w; B[r+4+l,(5+l)*nt+ix]=-1/w
    B*=1000*np.repeat([sq]*3+[sh]*2+[s/1000]*len(refs),nt); S=B@B.T
    return H,S

def info(H,G,S):
    L=cholesky(S,lower=True); hw=solve_triangular(L,H,lower=True); gw=solve_triangular(L,G,lower=True); u,sv,_=np.linalg.svd(gw,full_matrices=False); u=u[:,sv>sv[0]*1e-10]; hp=hw-u@(u.T@hw); J=hp.T@hp; return J,L,hw

def metrics(J):
    e=np.linalg.eigvalsh(J); rank=int(sum(e>max(e)*1e-10)); return (rank,delta**2*e[0]/c if rank==5 else 0.,sum(1/e) if rank==5 else np.inf,sum(np.log(e)) if rank==5 else -np.inf)

def write(name,rows):
    with open(ROOT/name,'w',newline='') as f: wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
qn,hn=plant(np.zeros(5),np.zeros(4)); configs=[r for z in range(4) for r in itertools.combinations(range(3),z)]
label=lambda r: ''.join('IMO'[j] for j in r) or 'None'
rows=[]; models={}
for refs in configs:
    for s in [.025,.05,.1,.2,.5]:
        H,S=design(refs,s,hn[0]); _,G=data(qn,hn,refs,qn); J,L,hw=info(H,G[0],S); rank,pdr,a,d=metrics(J); Jd,*_=info(H,G[0],np.diag(np.diag(S))); _,pd,_,_=metrics(Jd)
        rows.append(dict(config=label(refs),count=len(refs),noise=s,rank=rank,PDR=pdr,A_trace=a,D_logdet=d,diagonal_predicted_PDR=pd));
        if s==.1: models[refs]=(H,S,J,L,hw)
write('rgad_design_grid.csv',rows)
bench=[]
for s in [.025,.05,.1,.2,.5]:
    for budget in [1,2,3]:
        rr=[r for r in rows if r['noise']==s and r['count']==budget and r['rank']==5]
        for method,key,sign in [('E/RGAD','PDR',1),('A','A_trace',-1),('D','D_logdet',1),('Diagonal E','diagonal_predicted_PDR',1)]:
            b=max(rr,key=lambda r:sign*r[key]); bench.append(dict(noise=s,budget=budget,method=method,config=b['config'],PDR=b['PDR'],radius=delta/np.sqrt(b['PDR']),A_trace=b['A_trace'],D_logdet=b['D_logdet']))
write('rgad_benchmarks.csv',bench)
# Common random numbers across designs; new faults and nuisance values per trial.
f=np.column_stack([rng.uniform(0,2,(N,2)),rng.uniform(-1,1,(N,3))]); g=rng.uniform(-1,1,(N,4))*[100,125,.75,.75]
q,h=plant(f,g); qm=q+f[:,2:,None]/1000+rng.normal(0,sq,q.shape); hm=h+rng.normal(0,sh,h.shape); refq=q+rng.normal(0,sq,q.shape)
out=[]
for refs,(H,S,J,L,hw) in models.items():
    if metrics(J)[0]!=5: continue
    y,G=data(qm,hm,refs,refq)
    for mode in ['full','diagonal']:
        SS=S if mode=='full' else np.diag(np.diag(S)); LL=cholesky(SS,lower=True); HW=solve_triangular(LL,H,lower=True)
        # matched linear Gaussian check on fixed nominal design, correct covariance only
        if mode=='full':
            e=rng.multivariate_normal(np.zeros(5),np.linalg.inv(J),size=N); norm=np.linalg.norm(e,axis=1); out.append(dict(config=label(refs),test='matched Gaussian estimator law',covariance=mode,N=N,coverage=np.mean(np.einsum('ni,ij,nj->n',e,J,e)<=c),success=np.mean(norm<=delta),q95=np.quantile(norm,.95),RMSE=np.sqrt(np.mean(e**2)),max_bias=np.max(np.abs(e.mean(0))),median_radius=delta/np.sqrt(metrics(J)[1])))
        # Batched GLS with measured nuisance regressors, covariance frozen at nominal trajectory.
        Y=solve_triangular(LL,y.T,lower=True).T; GW=solve_triangular(LL,G.transpose(1,0,2).reshape(len(H),-1),lower=True).reshape(len(H),N,4).transpose(1,0,2)
        X=np.concatenate([np.broadcast_to(HW,(N,*HW.shape)),GW],axis=2); scale=np.linalg.norm(X,axis=1); X=X/scale[:,None,:]; normal=X.transpose(0,2,1)@X; rhs=np.einsum('nri,nr->ni',X,Y); est=np.linalg.solve(normal,rhs[:,:,None])[:,:,0]/scale; err=est[:,:5]-f
        V=np.linalg.inv(normal)[:,:5,:5]/(scale[:,:5,None]*scale[:,None,:5]); Ji=np.linalg.inv(V); norm=np.linalg.norm(err,axis=1); rad=np.sqrt(c*np.linalg.eigvalsh(V)[:,-1]); out.append(dict(config=label(refs),test='nonlinear raw sensors',covariance=mode,N=N,coverage=np.mean(np.einsum('ni,nij,nj->n',err,Ji,err)<=c),success=np.mean(norm<=delta),q95=np.quantile(norm,.95),RMSE=np.sqrt(np.mean(err**2)),max_bias=np.max(np.abs(err.mean(0))),median_radius=np.median(rad)))
write('rgad_monte_carlo.csv',out)
for r in out: print(r)
