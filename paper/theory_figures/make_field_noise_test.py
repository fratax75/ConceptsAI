"""
Learning as a field, noise on the response (Section 4.1 of the main text, working).
Same setting as make_field_test.py (one component, uniform contexts, noise 0.02). The field term of Eq. (16) is multiplied by alpha, chosen by minimising
the unbiased estimate of the error on new samples, (1/B)|y - S y|^2 + 2 s^2 tr(S)/B, with S the map from the responses to the field at the samples and s^2
the noise variance estimated from pseudo-residuals of three neighbouring samples (the local linear trend removed). Printed (medians over 10 records): the error on
new contexts with the strength of the clouds (alpha = 1), with the strength chosen this way, and with the best strength.
"""
import numpy as np, importlib.util
src=open("make_field_test.py").read().split("# 1. convergence")[0]; ns={}; exec(src,ns)
weight,funcs,xt_test=ns['weight'],ns['funcs'],ns['xt_test']
from scipy.sparse import diags, csr_matrix
from scipy.sparse.linalg import splu
rng=np.random.default_rng(3)
def smoother(X, M, alpha):
    g=np.linspace(-1,1,M); h=g[1]-g[0]; B=len(X); mid=0.5*(g[1:]+g[:-1]); w=alpha*weight(mid,X,"uniform")
    L=diags([np.r_[w,0]+np.r_[0,w],-w,-w],[0,1,-1],shape=(M,M))/h
    j=np.clip(((X+1)/h).astype(int),0,M-2); f=(X-g[j])/h
    I=csr_matrix((np.r_[1-f,f],(np.r_[np.arange(B),np.arange(B)],np.r_[j,j+1])),shape=(B,M))
    lu=splu(((I.T@I)/B+L).tocsc()); Z=lu.solve((I.T.toarray())/B)            # M x B: field on the grid per unit response
    return g, Z, I@Z                                                         # S = I Z, B x B
alphas=10.0**np.arange(-2,4.01,0.25)
print("strength of the field term chosen by the unbiased estimate of the error on new samples (Stein, Mallows), noise variance from pseudo-residuals of three neighbours")
for name,F in funcs.items():
    for B in (20,50,200):
        rows=[]
        for rep in range(10):
            X=rng.uniform(-1,1,B); Y=F(X)+0.02*rng.standard_normal(B)
            o=np.argsort(X); xs=X[o]; ys=Y[o]
            a_=(xs[2:]-xs[1:-1])/(xs[2:]-xs[:-2]); b_=(xs[1:-1]-xs[:-2])/(xs[2:]-xs[:-2])
            e=a_*ys[:-2]+b_*ys[2:]-ys[1:-1]; s2=np.mean(e**2/(a_**2+b_**2+1))       # pseudo-residuals of three neighbours, linear trend removed
            res=[]
            for a in alphas:
                g,Z,S=smoother(X,1500,a); fit=S@Y
                sure=np.mean((Y-fit)**2)+2*s2*np.trace(S)/B
                test=np.mean((np.interp(xt_test,g,Z@Y)-F(xt_test))**2)
                res.append((sure,test))
            res=np.array(res); k=int(np.argmin(res[:,0])); kc=int(np.argmin(np.abs(alphas-1)))
            rows.append((res[kc,1],res[k,1],res[:,1].min(),alphas[k]))
        r=np.median(np.array(rows),0)
        print(f"  {name:12s} B={B:4d}: cloud strength (alpha=1) {r[0]:.2e} | strength by SURE {r[1]:.2e} (alpha {r[3]:.2g}) | best strength {r[2]:.2e}")
