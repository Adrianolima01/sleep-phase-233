"""Construct dense predictors from scalp geometry, EEG and physiology alone."""
from base import *
from itertools import product
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment
import continuous as con
from dense import voxels
from sheets import radial_expansion
from model import sensors
from sphere import units,STEP,GAMMA_NT,TE
from study import data
from signals import clip,fir,integrate,sampling,OFFSET
from numpy.polynomial.legendre import leggauss

SCALE=GAMMA_NT*TE
FRONTAL=("F3","Fz","F4")
LAGS=(-3000,-1000,-500,-250,-120,-60,-30,0,30,60,120,250,500,1000,3000)
def frontidx():
    names=sensors(REF)[0]
    return [names.index(name) for name in FRONTAL]

def frontal():
    directions=sensors(REF)[1]
    idx=frontidx()
    n=units(directions[idx].mean(0))
    l=con.degree_ids(11)[1:]
    # Heat kernel on the sphere, angular width 0.32 radians. The monopole
    # is both magnetically and electrically irrelevant to these scores.
    h=con.harmonics(n[None],11)[0,1:]*np.exp(-.5*.32**2*l*(l+1))
    q=radial_expansion(11)@h
    V=con.voltage(directions,12,kind="four")*.001
    voltage=V@q
    unit=float((voltage-voltage.mean())[idx].mean())
    check(unit>0,"frontal sign")
    return q/unit,dict(center_ras=n.tolist(),unit_uV_nAm=unit,normalization="F3 Fz F4 average minus the common scalp mean, in microvolts")

def field_geometry(folder):
    folder.mkdir(parents=True,exist_ok=True)
    q,info=frontal()
    with np.load(REF/"uniform_witness.npz") as a:
        D=a["sheet_surface_primary"]
        W=a["sheet_reference"]
    check(np.linalg.norm(con.charge(12)@D)<1.e-8*np.linalg.norm(con.charge(12)@W),"invisible direction")
    X=np.c_[q,D,W]
    axis,wt=leggauss(2)
    info["slices"]=[]
    for k in range(50):
        i,j,pos=voxels(k)
        result=np.zeros((len(pos),X.shape[1]))
        for item in product(range(2),repeat=3):
            f=list(item)
            for start in range(0,len(pos),360):
                s=slice(start,start+360)
                p=pos[s]+axis[f]*STEP/2
                result[s]+=(con.lead(p,12,kinds=("four",))["four"]@X)*(np.prod(wt[f])/8)
        path=folder/f"lead{k:02d}.npz"
        np.savez(path,frontal=result[:,:1],silent=result[:,1:57].astype("f4"),ref=result[:,57:].astype("f4"))
        info["slices"].append(digest(path))
        if k%10==0:print("Field grid",k+1,flush=True)
    save(folder/"fields.json",info)

def getmaps(k,cache,folder):
    i,j,p=voxels(k)
    with np.load(cache/"dense"/f"slice_{k:02d}.npz") as z,np.load(folder/f"lead{k:02d}.npz") as q:
        check(np.linalg.norm(q["ref"]-z["ref"])<1.e-6*np.linalg.norm(z["ref"]),"fixed lattice")
        maps={name:z[key].astype(float)*SCALE for name,key in (("Z","ref"),("D","deep"),("X","x"),("Y","y"))}
        maps["S"]=q["silent"].astype(float)*SCALE
        maps["F"]=q["frontal"].astype(float)*SCALE
    return i,j,p,maps

def cycle_swap(z):
    """Match the two endpoints of each increment on three circular phases."""
    tr=z[:,[12,13,16,17,21,22],:].reshape(-1,z.shape[2])
    x=np.vstack([tr[:,:-1],tr[:,1:]]).T
    cost=cdist(x,x,"sqeuclidean")/(x.shape[1]/2)
    n=len(x);j=np.arange(n)
    blocked=np.abs(j[:,None]-j[None,:])<6
    allowed=np.where(blocked,1.e5,cost)
    a,b=linear_sum_assignment(allowed)
    check(np.array_equal(a,j) and len(set(b))==n and np.min(abs(a-b))>=6,"cycle separation")
    return b,dict(matched_chord2=float(cost[a,b].mean()),available_chord2=float(cost[~blocked].mean()),
        median_separation_s=float(np.median(abs(a-b))*3),min_separation_s=int(min(abs(a-b))*3))

def eeg(cache,r,n):
    # Use the exact original corrected signal and recompute the frontal timing
    # against the saved design. No outcome is used to choose the clock.
    levels,_,z=data(cache,r)
    x,start,names=clip(cache,r,REF)
    f=fir((x[frontidx()].mean(0)-x.mean(0))[None,:],(.5,2))[0]
    u=levels[...,:n];J=u[:,frontidx()].mean(1)
    check(z.shape==(50,26,200) and u.shape==(50,56,n),"EEG shape")
    fe={}
    for ms in LAGS:
        tag="lag"+str(ms)
        fe[tag]=integrate(f,sampling(start,lag=ms/1000.)[:,:n])[0]
    np.testing.assert_allclose(fe["lag0"],J,atol=2.e-8)
    fe["volume"]=integrate(f,sampling(start,offset=np.zeros(50))[:,:n])[0]
    fe["parity"]=integrate(f,sampling(start,offset=OFFSET[np.arange(50)^1])[:,:n])[0]
    fe["positive"]=np.maximum(J,0.)
    fe["negative"]=np.minimum(J,0.)
    # Use the first 24 frames for image calibration. Exclude the bridge.
    reg=z[...,CAL:n]
    perm,quality=cycle_swap(reg)
    E=np.diff(u[...,CAL:],axis=2)
    vec={k:np.diff(v[:,CAL:],axis=1) for k,v in fe.items()}
    vec["cycle"]=vec["lag0"][:,perm]
    return dict(E=E,F=vec,Z=np.diff(reg,axis=2),perm=perm,quality=quality)

def verify_geometry(cache,folder):
    info=read(folder/"fields.json")
    check(info["slices"]==[digest(folder/f"lead{j:02d}.npz") for j in range(50)],"geometry digests")
    check(len(info["slices"])==50,"grid count")
    for j in range(50):getmaps(j,cache,folder)
    return info

if __name__=="__main__":
    cache,folder=map(Path,sys.argv[1:])
    field_geometry(folder)
    print(verify_geometry(cache,folder)["center_ras"])
