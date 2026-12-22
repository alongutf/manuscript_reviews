# PILOT, TO BE CONTINUED. See documents/second_revision/analyses/rewired_mixture_simulation.md
import os,json,time
import rewired_mixture_matched_modules_pilot as q  # sets thread limits and sys.path
import numpy as np,src.simulations as s
def job(a):
    rep,chi=a; rng=np.random.default_rng(rep); mu=s.draw_gene_means(q.P,seed=500+rep,inv_gamma_scale=.05)
    R=s.generate_gram_hub_matrix(q.P,chi,1.5,.2,seed=20+100*rep)
    ps=[q.pop(R,mu,np.arange(q.P) if j==0 else q.relabel(mu,'strat',rng),q.N if j==0 else q.N//2,rep*1000+j) for j in range(4)]
    return dict(rep=rep,chi=chi,nz=float((ps[0]>0).mean()),pure=q.g(ps[0]),k2=q.g(np.vstack([p[:500] for p in ps[:2]])),k4=q.g(np.vstack([p[:250] for p in ps])))
if __name__=='__main__':
    from multiprocessing import Pool
    with Pool(6) as p: r=p.map(job,[(i,c) for c in (.3,.4,.5) for i in range(4)],chunksize=1)
    json.dump(r,open(os.path.join(q._LOGS,f'rewired_mixture_chi_pilot_{time.strftime("%Y%m%d_%H%M%S")}.json'),'w'),indent=1)
    for c in (.3,.4,.5):
        x=[y for y in r if y['chi']==c]
        print(c,'nz',round(np.mean([y['nz'] for y in x]),3),*[f"{k} med {np.median([y[k] for y in x]):.2f} {[y[k] for y in x]}" for k in ('pure','k2','k4')],sep='\n  ')
