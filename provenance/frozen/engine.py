"""Increment-level direct test. Neither the optimizer nor the regressors see held phase.
All quantities use radians except log-magnitude and explicitly labeled columns.
"""
from base import *
from predict import eeg,getmaps,CAL,SCALE,LAGS
from numpy.linalg import norm
import nibabel as nib
from sphere import STEP

NAMES=("F","Z","D","X","Y","S")
RESP=("phase","angle","log_magnitude","plus06","minus06","deep06","plusZ06","motion")
TAGS=("base","adjusted","strict")
EFFECTS=(("F",""),("F","D"),("Z","D"),("F","DZ"),("Z","DF"),("X","DYZ"),("Y","DXZ"),("Z","DXY"),
         ("Z","DS"),("S","DZ"),("D","F"),("A","D"),("B","D"),("D",""))
def read_images(path,first,n,total):
    # Caller validates the typed key, path, release size and hash first.
    im=nib.load(path,keep_file_open=True)
    check(im.shape==(96,72,50,total) and im.get_data_dtype().kind=="c","complex image grid")
    check("".join(nib.aff2axcodes(im.affine))=="PLS","orientation")
    np.testing.assert_allclose(im.header.get_zooms()[:3],STEP*1000,atol=1.e-5)
    check(0<=first and first+n<=total,"image indices")
    v=np.asarray(im.dataobj[...,first:first+n],dtype=np.complex64)
    check(v.shape==(96,72,50,n),"window shape")
    return v

def orth(z,rtol=1e-10):
    # Each row is a time series or spatial pattern.
    a=z/np.maximum(norm(z,axis=1,keepdims=True),1.e-15)
    _,s,b=np.linalg.svd(a,full_matrices=False)
    return b[s>rtol*s[0]]

def residual(y,b):
    return y-(y@b.T)@b

def timebasis(z):
    # Scaling and centering use only the supplied time indices.
    return orth(np.vstack([np.ones(z.shape[1]),z-z.mean(1,keepdims=True)]))

def fold_operators(z):
    """Return out-of-training residual transforms for a temporal design.

    Each observation is a frame difference. Exclude the five neighboring
    differences from training at both test boundaries.
    """
    n=z.shape[1]
    for k,test in enumerate(np.array_split(np.arange(n),4)):
        train=np.flatnonzero((np.arange(n)<test[0]-5)|(np.arange(n)>test[-1]+5))
        check(len(train)>z.shape[0]+4,"short fold")
        mean=z[:,train].mean(axis=1,keepdims=True)
        q=np.vstack([np.ones(n),z-mean])
        q/=np.maximum(norm(q[:,train],axis=1,keepdims=True),1.e-12)
        inv=np.linalg.pinv(q[:,train],rcond=1.e-9)
        a=np.eye(n)[:,train];b=np.eye(n)[:,test]
        for weight,sub in [(a,train),(b,test)]:
            weight[train]-=inv@q[:,sub]
        yield k,train,test,a,b

def whiten(p,V,q,strict):
    x,y=p[:,0]/.08,p[:,1]/.08
    cols=[np.ones(len(p)),x,y]
    if strict:cols+=[x*x,x*y,y*y]
    root=np.sqrt(q)
    b=orth(np.stack(cols)*root)
    if strict:
        # First three noise fields from *calibration* data only.
        A=residual((V*root[:,None]).T,b)
        _,s,P=np.linalg.svd(A,full_matrices=False)
        b=orth(np.vstack([b,P[:min(3,int(np.sum(s>1.e-8*s.max())))]]))
    def action(Y):
        return residual((Y*root[:,None]).T,b).T
    return action

def coordinate(label):
    v=np.zeros(len(NAMES))
    if label=="A":v[1]=1;v[5]=1
    elif label=="B":v[1]=1;v[5]=-1
    else:v[NAMES.index(label)]=1
    return v

def adjust(G,label,control):
    u=coordinate(label)
    if control:
        C=np.column_stack([coordinate(k) for k in control])
        C=C/np.sqrt(np.diag(C.T@G@C))
        c=C.T@G@C
        check(np.linalg.cond(c)<1.e9,"singular partial regression")
        u=u-C@np.linalg.solve(c,C.T@G@u)
    return u

def effect(G,b,label,control):
    u=adjust(G,label,control)
    d=coordinate(label)
    ss=float(u@G@u)
    v=u@b
    ratio=ss/float(d@G@d)
    check(ratio>1.e-9 and np.isfinite(v).all(),"unidentified effect")
    return ss,ratio,v/ss

def forcv(out,z,phi):
    # Work with small time-by-time sufficient statistics. The held transform
    # applies temporal nuisance coefficients fit using training increments only.
    P=np.vstack(phi)
    n=z.shape[1]
    second=(P@P.T).reshape(len(phi),n,len(phi),n).transpose(0,2,1,3)
    for j,tr,ts,a,b in fold_operators(z):
        for k,op in enumerate((a,b)):
            out[j,k]+=np.einsum("abij,ij->ab",second,op@op.T,optimize=True)

def cv_table(moments):
    rows=[]
    for col,label in enumerate(("F","Z","cycle_F")):
        for j,(train,test) in enumerate(moments):
            # Predictors F, Z, cycle F, deep field, observed phase.
            q=[col,3]
            beta=np.linalg.solve(train[np.ix_(q,q)],train[q,4])
            deep=train[3,4]/train[3,3]
            align=train[3,col]/train[3,3]
            base=test[4,4]-2*deep*test[3,4]+deep**2*test[3,3]
            ss=test[col,col]-2*align*test[col,3]+align**2*test[3,3]
            xy=test[col,4]-deep*test[col,3]-align*test[3,4]+deep*align*test[3,3]
            check(base>0 and ss>0,"held SSE")
            # Explicit full-model expansion must agree with partial regression.
            fitted=test[4,4]-2*beta@test[q,4]+beta@test[np.ix_(q,q)]@beta
            np.testing.assert_allclose(base-fitted,2*beta[0]*xy-beta[0]**2*ss,rtol=1.e-7,atol=1.e-9*base)
            rows.append(dict(model=label,fold=j,train_beta=float(beta[0]),base_sse=float(base),held_energy=float(ss),
                       held_cross=float(xy),reduction=float(2*beta[0]*xy-beta[0]**2*ss)))
    return rows

def profiles(seq):
    keys=["lag"+str(v) for v in LAGS]+["cycle","parity","volume","negative","positive"]
    n=seq["E"].shape[-1]
    keys+=["roll"+str(i) for i in range(n)]
    return keys

def update_profiles(out,seq,k,b,P,D,Y):
    # Keep deep alternative at its true time. Only the candidate changes.
    v=seq["F"]["lag0"][k]
    keys=profiles(seq);n=len(v)
    F=np.stack([seq["F"][name][k] for name in keys[:-n]]+[np.roll(v,i) for i in range(n)])
    Q=residual(F,b)
    p=P[:,0]
    h=p@p
    out[:,0]+=np.einsum("ij,ij->i",Q,Q)*h
    out[:,1]+=Q@(p@D)
    out[:,2]+=Q@(p@Y)
    out[:,3]+=h*(Q@Q[keys.index("lag0")])
    out[:,4]+=h*(Q@Q[keys.index("negative")])

def raw_arrays(u,fields,p,noise):
    # Fixed spatial weights come from the first 24 frames only.
    aa=np.abs(u)
    live=(np.isfinite(u)&(aa>0))
    theta=np.angle(u[:,1:]*u[:,:-1].conj())
    ok=live[:,1:]&live[:,:-1]
    theta=np.where(ok,theta,0.)
    calibration=np.sin(theta[:,:CAL-1])
    V=calibration-calibration.mean(1,keepdims=True)
    variance=(V*V).mean(1)
    floor=max(np.median(variance)*.25,1.e-10)
    q=1/np.maximum(floor,variance)
    q/=np.median(q)
    ph=theta[:,CAL:];valid=ok[:,CAL:]
    log=np.log(np.where(live,aa,1.))
    mag=np.where(valid,np.diff(log[:,CAL:],axis=1),0.)
    f=fields["F"];d=fields["D"];z=fields["Z"]
    # A deliberate nuisance follows one pose increment and has a smooth
    # non-planar profile. Its RMS is matched to the injected frontal change.
    art=np.outer(p[:,0]*p[:,1],noise[0])
    art*=.6*norm(f)/max(1.e-16,norm(art))
    def add(delta):return np.where(valid,np.sin(ph+delta),0.)
    resp=(np.sin(ph),ph,mag,add(.6*f),add(-.6*f),add(.6*d),add(.6*z),add(art))
    return V,q,resp,int(np.sum(~valid))

def analyze(images,seq,cache,folder):
    m=images.shape[-1]-CAL-1
    names=profiles(seq)
    check(seq["E"].shape==(50,56,m),"timing")
    check(np.isfinite(images[...,0]).all(),"nonfinite calibration image")
    threshold=.15*np.percentile(abs(images[...,0]),95)
    counts=[];missing=0
    st=np.zeros((3,len(NAMES),len(NAMES)))
    co=np.zeros((3,len(NAMES),len(RESP)))
    yy=np.zeros((3,len(RESP)))
    lag=np.zeros((len(names),5))
    moments=np.zeros((4,2,5,5))
    for k in range(50):
        i,j,p,M=getmaps(k,cache,folder)
        raw=images[i,j,k].astype(complex)
        calibration=raw[:,:CAL]
        keep=(np.median(abs(calibration),axis=1)>threshold)&np.all(np.isfinite(calibration)&(abs(calibration)>0),axis=1)
        if keep.sum()<80:
            counts.append(0)
            continue
        counts.append(int(keep.sum()))
        p=p[keep];raw=raw[keep]
        z=seq["Z"][k]
        E=seq["E"][k]
        f=seq["F"]["lag0"][k]
        P=M["F"][keep]
        maps={name:(P*f if name=="F" else M[name][keep]@E) for name in NAMES}
        V,q,Y,nbad=raw_arrays(raw,maps,p,z)
        missing+=nbad
        flat=whiten(p,V,q,False)
        bb=timebasis(z)
        for v,strict in ((0,False),(2,True)):
            action=whiten(p,V,q,True) if strict else flat
            # Column order F, Z, D, X, Y, S, then responses.
            vals=[action(x) for x in [*maps.values(),*Y]]
            if not strict:
                temporal=[np.ones((1,m))/np.sqrt(m),bb]
                shift_F=action(P)*seq["F"]["cycle"][k]
                forcv(moments,z,[x.T for x in (vals[0],vals[1],shift_F,vals[2],vals[len(NAMES)])])
                update_profiles(lag,seq,k,bb,action(P),vals[2],vals[len(NAMES)])
            else:temporal=[bb]
            for it,T in enumerate(temporal):
                block=v+it
                arr=np.stack([residual(y,T).ravel() for y in vals])
                n=len(NAMES)
                st[block]+=arr[:n]@arr[:n].T
                co[block]+=arr[:n]@arr[n:].T
                yy[block]+=np.einsum("ij,ij->i",arr[n:],arr[n:])
                del arr
            del vals
        del maps,V,Y,raw
    check(sum(counts)>30000 and sum(n>0 for n in counts)>=25,"insufficient coverage")
    quality=dict(voxels=sum(counts),valid_slices=sum(n>0 for n in counts),min_slice=min(counts),
               n_increments=m,invalid_fraction=float(missing/(sum(counts)*m)),**seq["quality"])
    stats=dict(G=st,cross=co,power=yy,lag=lag,folds=moments,n_sites=np.array(counts))
    return stats,quality

def report(stats,seq):
    st=stats["G"];co=stats["cross"];yy=stats["power"];lag=stats["lag"]
    rows=[]
    for tag,G,b,energy in zip(TAGS,st,co,yy):
        for v,nuis in EFFECTS:
            ss,ratio,value=effect(G,b,v,nuis)
            # The exposure denominator for log-magnitude is the identical
            # phase predictor in radians. It has different response units.
            by=dict(zip(RESP,map(float,value)))
            rows.append(dict(level=tag,model=v,partial=nuis or "none",beta=by["phase"],
               design_ss=ss,retained=ratio,score_norm=by["phase"]*np.sqrt(ss),
               raw_angle=by["angle"],log_magnitude=by["log_magnitude"],
               phase_fraction=by["phase"]**2*ss/float(energy[0]),
               logmag_fraction=by["log_magnitude"]**2*ss/float(energy[2]),
               **{k+"_recovered":by[k]-by["phase"] for k in RESP[3:]}))
    names=profiles(seq)
    G=st[1];b=co[1,:,0]
    i=NAMES.index("D")
    ss=lag[:,0]-lag[:,1]**2/G[i,i]
    y=lag[:,2]-lag[:,1]*b[i]/G[i,i]
    overlap=lag[:,3]-lag[:,1]*G[i,0]/G[i,i]
    check(min(ss)>1.e-16,"rank-one timing")
    score=y/np.sqrt(ss)
    beta=y/ss
    rho=overlap/np.sqrt(ss*ss[names.index("lag0")])
    main=next(x["beta"] for x in rows if x["level"]=="adjusted" and x["model"]=="F" and x["partial"]=="D")
    for name in ("lag0","roll0"):
        np.testing.assert_allclose(main,beta[names.index(name)],rtol=1.e-7,atol=1.e-8)
    cyc=[dict(name=name,beta=beta[k],normalized=score[k],correlation=rho[k],energy=ss[k])
           for k,name in enumerate(names)]
    neg,pos=[names.index(k) for k in ("negative","positive")]
    off=lag[pos,4]-lag[pos,1]*lag[neg,1]/G[i,i]
    both=np.linalg.solve([[ss[neg],off],[off,ss[pos]]],y[[neg,pos]])
    half=dict(negative=both[0],positive=both[1])
    q=beta[names.index("roll0"):];sn=score[names.index("roll0"):]
    null=q[6:-5];null_scaled=sn[6:-5]
    check(len(null)>=62,"short shift ensemble")
    half.update(shift_sd=float(np.std(null)),shift_median=float(np.median(null)),
       shift_low=float(np.quantile(null,.025)),shift_high=float(np.quantile(null,.975)),
       normalized_abs_tail=float((sum(abs(null_scaled)>=abs(sn[0]))+1)/(len(null)+1)),
       matched_beta=float(beta[names.index("cycle")]))
    return rows,cyc,cv_table(stats["folds"]),half
