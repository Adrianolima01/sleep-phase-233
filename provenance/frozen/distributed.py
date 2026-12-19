"""Physiology-matched and circular controls for the distributed field.

Time-dependent predictors are permuted before nuisance fitting. The actual
voxelwise nuisance design and the deep competitor remain at their true times.
Also retain the two EEG-equivalent alternatives and both orthogonal axes.
"""
from base import *
from predict import getmaps,eeg,CAL
from engine import read_images,timebasis,residual,whiten
from scipy import fft

VARIANTS=("Z","X","Y","A","B")

def shiftgram(X,Y,D,T,perm):
    # Return the Gram and two cross-products of X[:,p] M, with M=I-T'T.
    # Columns of Y and D have already been projected.
    n=X.shape[1];idx=np.arange(n)
    P=np.vstack([(idx[None,:]-idx[:,None])%n,perm])
    a=X.T@X
    b=X.T@Y
    c=X.T@D
    # Roll both indices of the temporal projection in lockstep. FFT sums
    # diagonal cross-correlations without materializing n by n by n arrays.
    H=T.T@T
    I=idx[:,None]
    def diagonals(v):return v[I,(I+idx)%n]
    f=fft.rfft(diagonals(a),axis=0)
    g=fft.rfft(diagonals(H),axis=0)
    removed=fft.irfft(np.sum(g*f.conj(),axis=1),n=n)
    consumed=float(np.sum(H*a[perm,:][:,perm]))
    return np.stack([np.trace(a)-np.r_[removed,consumed],
                     c[P,idx].sum(1),b[P,idx].sum(1)],axis=1)

def run(cache,prep,r,images):
    seq=eeg(cache,r,images.shape[-1])
    n=len(seq["perm"])
    scores=np.zeros((5,n+1,3))
    yy=0.;dd=0.;dy=0.
    thresh=.15*np.percentile(abs(images[...,0]),95)
    for k in range(50):
        i,j,p,fields=getmaps(k,cache,prep)
        u=images[i,j,k,:].astype(complex)
        t=u[:,:CAL]
        keep=(np.median(abs(t),axis=1)>thresh)&np.all(np.isfinite(t)&(abs(t)>0),axis=1)
        if keep.sum()<80:continue
        u=u[keep]
        z=u[:,1:]*u[:,:-1].conj()
        y=np.sin(np.angle(np.where(np.isfinite(z)&(abs(z)>0),z,1.)))
        variance=y[:,:CAL-1].var(1)
        q=1/np.maximum(variance,max(1.e-10,.25*np.median(variance)))
        q/=np.median(q)
        action=whiten(p[keep],None,q,False)
        T=timebasis(seq["Z"][k])
        Y=residual(action(y[:,CAL:]),T)
        X={v:action(g[keep]@seq["E"][k]) for v,g in fields.items() if v!="F"}
        D=residual(X["D"],T)
        yy+=np.vdot(Y,Y);dd+=np.vdot(D,D);dy+=np.vdot(Y,D)
        X["A"]=X["Z"]+X["S"];X["B"]=X["Z"]-X["S"]
        for j,key in enumerate(VARIANTS):
            scores[j]+=shiftgram(X[key],Y,D,T,seq["perm"])
    denom=scores[:,:,0]-scores[:,:,1]**2/dd
    cov=scores[:,:,2]-scores[:,:,1]*(dy/dd)
    check(np.min(denom)>0 and yy>0,"exposure")
    beta=cov/denom
    standardized=cov/np.sqrt(denom)
    curves=[];stats=[]
    for label,b,v,e in zip(VARIANTS,beta,standardized,denom):
        offsets=b[6:n-5];zz=v[6:n-5]
        stats.append(dict(**ids(r),model=label,beta=b[0],cycle=b[-1],
                   normalized=v[0],cycle_normalized=v[-1],shift_median=np.median(offsets),
                   shift_sd=offsets.std(),shift_lower=np.quantile(offsets,.025),shift_upper=np.quantile(offsets,.975),
                   normalized_abs_tail=(sum(abs(zz)>=abs(v[0]))+1)/(len(zz)+1)))
        for i in range(n+1):
            curves.append(dict(**ids(r),model=label,offset=i if i<n else "cycle",
                               beta=b[i],normalized=v[i],ss=e[i]))
    return stats,curves

def check_curves(folder,runs):
    t=Tables(folder)
    for r in runs:
        for m in VARIANTS:
            kw=dict(run_id=r["run_id"],model=m)
            v=t.one("distributed",**kw)
            q=t("distributed_shifts",**kw)
            check(q[-1]["offset"]=="cycle" and q[0]["offset"]=="0","labels")
            np.testing.assert_allclose([float(q[0]["beta"]),float(q[-1]["beta"])],
                [float(v["beta"]),float(v["cycle"])],atol=1.e-8)
            # For X and Y the main table adjusts for other field directions,
            # while the shifted analysis keeps just the common deep comparator.
            if m in ("Z","A","B"):
                e=t.one("effects",level="adjusted",partial="D",**kw)
                np.testing.assert_allclose([float(v["beta"]),float(v["normalized"])],
                                    [float(e["beta"]),float(e["score_norm"])],atol=1.e-8)
            b=np.array([float(z["beta"]) for z in q])
            n=np.array([float(z["normalized"]) for z in q])
            ss=np.array([float(z["ss"]) for z in q])
            np.testing.assert_allclose(n,b*np.sqrt(ss),atol=1.e-9)
            ref=n[6:-6]
            np.testing.assert_allclose((1+sum(abs(ref)>=abs(n[0])))/(1+len(ref)),float(v["normalized_abs_tail"]))
            np.testing.assert_allclose(np.std(b[6:-6]),float(v["shift_sd"]))
    print("Checked",5*len(runs),"distributed shift profiles",flush=True)

def main(cache,prep,folder,runs,lookup):
    allrows=[];details=[]
    for r in runs:
        if "awake" in r:a,n,total=0,100,100
        else:
            m=approved(r["run_id"])
            a,n,total=m["start"],N,m["volumes"]
        stats,curves=run(cache,prep,r,read_images(lookup(r),a,n,total))
        allrows.extend(stats);details.extend(curves)
        print("Compared field directions",r.get("awake",r["run_id"]),flush=True)
    csv_out(folder/"distributed.csv",allrows)
    csv_out(folder/"distributed_shifts.csv",details)
    check_curves(folder,runs)

if __name__=="__main__":
    cache,prep,folder=map(Path,sys.argv[1:])
    idx,_=release(cache,False)
    main(cache,prep,folder,controls(),lambda r:get(cache/"data",idx,r["awake"],"awake"))
