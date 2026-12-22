# PILOT, TO BE CONTINUED. See documents/second_revision/analyses/rewired_mixture_simulation.md
# Usage: python rewired_mixture_matched_modules_pilot.py <inv_gamma_scale> <processes>
# Same R (module sizes, strengths, hubs) for every sub-population of a replicate;
# only gene identities differ. arms:
#  strat = genes relabelled within expression-rank bins of 20 -> each module keeps its expression composition too
#  rand  = genes relabelled at random (module expression composition changes)
#  seeds = old design: new Pareto draw per population (sizes+strengths differ) + random relabelling
import os,sys
_REPO=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_LOGS=os.path.join(_REPO,'results','simulation_results','logs')
import json,time
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ[v]='2'
sys.path.insert(0,_REPO)
import io,contextlib,numpy as np
import src.simulations as s
P,N,CHI=2000,1000,.8
_L={}
def mvn(mean,cov,size):   # same distribution as np multivariate_normal, cached Cholesky for speed
    k=id(cov)
    if k not in _L: _L[k]=np.linalg.cholesky(cov+1e-9*np.eye(len(cov)))
    return np.random.standard_normal((size,len(cov)))@_L[k].T
np.random.multivariate_normal=mvn
def relabel(mu,kind,rng):
    # o[i] = gene identity that takes structural position i
    if kind=='rand': return rng.permutation(P)
    r=np.argsort(mu); o=np.empty(P,int)
    for b in range(0,P,20): o[r[b:b+20]]=rng.permutation(r[b:b+20])
    return o
def pop(R,mu,o,n,seed):
    X=s.simulate_scRNA_data(n,P,sigma=R,dropout_rate=1.0,seed=seed,gene_mu=mu[o])[1]
    Y=np.empty_like(X); Y[:,o]=X; return Y
def g(X):
    np.random.seed(1)
    with contextlib.redirect_stdout(io.StringIO()): return round(s.gmp_cor(X,norm_sum=100)['gmp_cor'],2)
def job(a):
    rep,scale=a; rng=np.random.default_rng(rep); mu=s.draw_gene_means(P,seed=500+rep,inv_gamma_scale=scale)
    R,st=s.generate_gram_hub_matrix(P,CHI,1.5,.2,seed=20+100*rep,return_structure=True)
    I=np.arange(P); out=dict(rep=rep,scale=scale,largest=int(st['sizes'].max()))
    A=pop(R,mu,I,N,rep*1000); out['pure_A']=g(A); out['nonzero']=float((A>0).mean())
    st_p=[A]+[pop(R,mu,relabel(mu,'strat',rng),N if j==1 else N//2,rep*1000+j) for j in range(1,8)]
    out['pure_B_strat']=g(st_p[1])
    for k in (2,4,8): out[f'strat_k{k}']=g(np.vstack([p[:N//k] for p in st_p[:k]]))
    B=pop(R,mu,relabel(mu,'rand',rng),N,rep*1000+20); out['pure_B_rand']=g(B); out['rand_k2']=g(np.vstack([A[:500],B[:500]]))
    R2=s.generate_gram_hub_matrix(P,CHI,1.5,.2,seed=21+100*rep)
    C=pop(R2,mu,relabel(mu,'rand',rng),N,rep*1000+30); out['pure_B_seeds']=g(C); out['seeds_k2']=g(np.vstack([A[:500],C[:500]]))
    return out
if __name__=='__main__':
    from multiprocessing import Pool
    scale=float(sys.argv[1]); procs=int(sys.argv[2])
    with Pool(procs) as p: r=p.map(job,[(i,scale) for i in range(6)],chunksize=1)
    json.dump(dict(params=dict(P=P,N=N,chi=CHI,dropout=1.0,pareto=1.5,hub_p=.2,nb_r=.5,scale=scale,reps=6),runs=r),open(os.path.join(_LOGS,f'rewired_mixture_matched_modules_scale{scale}_{time.strftime("%Y%m%d_%H%M%S")}.json'),'w'),indent=1)
