"""The fixed folded comparator. All preparation uses only EEG and the template."""
from base import *
from predict import CAL,SCALE
from folded import geometry
from ambiguity import residual_time,covariance,remove,inner
from study import data
from bounds import Family,solve
from resolution_core import inputs
from individual import bracket,LENGTHS
from resolution import project
from scipy.linalg import helmert

def one(cache,r,n,a):
    _,_,W,G,Z,spaces,_,_=a
    l,_,z=data(cache,r)
    L=l[...,CAL:n];E,_=residual_time(L,z[...,CAL:n])
    X=(G@W)@E;D=Z@E;R=remove(X,D)
    edit,cert=solve(Family(G,E,R,W,covariance(L),spaces["both"],D),budgets=(1.,))[1.]
    U=R+remove((G@edit)@E,D)
    check(cert["gap"]<3.e-6 and inner(U,R)>0,"folded detector")
    return dict(R=R*SCALE,ordinary=R/(inner(R,R)*SCALE),bounded=U/(inner(U,R)*SCALE),
        guarantee=cert["worst_gain"],white_sd=cert["white_sd_factor"],gap=cert["gap"]),E

def spatial_ids(coords):
    from anatomy import CENTER
    from sphere import STEP
    x=(coords-CENTER)/STEP
    i=np.rint(47.5-x[...,1]).astype(int)
    j=np.rint(35.5-x[...,0]).astype(int)
    k=np.rint(24.5+x[...,2]).astype(int)
    np.testing.assert_allclose(x,np.stack([35.5-j,47.5-i,k-24.5],axis=-1),atol=1.e-8)
    check(i.min()>=0 and i.max()<96 and j.min()>=0 and j.max()<72 and k.min()==0 and k.max()==49,"lattice")
    return i,j,k

def prepare(cache,folder):
    folder.mkdir(parents=True,exist_ok=True)
    a=geometry(cache,(20484,768,"flat"))
    i,j,k=spatial_ids(a[1]["coords"])
    stats={};s=inputs(cache,REF,stats)
    C=(helmert(56)@(s["interp"]@s["nodes"])).T
    U=s["U"];L=s["L"];B=s["B"];J=U.T@(L@U)
    names=[];blocks=[]
    # Check the broader relaxed change family with one electrode solver.
    # The main bound constrains strength and roughness separately.
    for r in selected():
        f,e=one(cache,r,N,a)
        for label in ("ordinary","bounded"):
            mat=(f[label]*SCALE@e.transpose(0,2,1))@B.T
            A=s["G"]@mat.reshape(4800,55)
            np.testing.assert_allclose(np.sum(A*U),1.,atol=1.e-8)
            names.append((r,label))
            blocks.append(A)
        print("Fixed weights",r["run_id"],f["guarantee"],flush=True)
    X=np.hstack(blocks);report=[]
    for d in LENGTHS:
        Y,quality=project(X,C,L,d)
        for index,(r,label) in enumerate(names):
            y=Y[:,index*55:(index+1)*55]
            g,K=bracket(y.T@y,y.T@(L@y),J,d)
            val=1.-np.sum(blocks[index]*(y@K))
            check(abs(val-g["gain_lower"])<1e-7,"filter bound")
            report.append(dict(**ids(r),filter=label,length_mm=d,**g,**quality))
    csv_out(folder/"extension_filters.csv",report)
    print("Verified conditional bounds for the three EEG designs",flush=True)

def circular_score(w,y):
    # Dot products after rolling the response by each whole-frame offset.
    a=np.fft.rfft(w,axis=-1)
    b=np.fft.rfft(y,axis=-1)
    return np.fft.irfft((a*b.conj()).sum(axis=(0,1)),n=w.shape[-1])

def score(cache,r,images,a):
    i,j,k=spatial_ids(a[1]["coords"])
    f,_=one(cache,r,images.shape[-1],a)
    V=images[i,j,k,CAL:].astype(complex)
    A=V[:,:,1:]*V[:,:,:-1].conj()
    bad=~np.isfinite(A)|(np.abs(A)==0)
    theta=np.angle(np.where(bad,1.,A))
    frac=float(bad.mean())
    out=[];null={}
    for label in ("ordinary","bounded"):
        w=f[label]
        y=np.where(bad,0.,np.sin(theta))
        measured=inner(w,y)
        shifts=circular_score(w,y)
        np.testing.assert_allclose(measured,shifts[0],atol=1.e-8)
        x=f["R"]
        added=inner(w,np.where(bad,0.,np.sin(theta+.6*x))-y)
        null[label]=shifts
        selected_shifts=shifts[6:-5]
        out.append(dict(**ids(r),filter=label,beta=measured,null_sd=float(selected_shifts.std()),
              shift_abs_tail=float((1+sum(abs(selected_shifts)>=abs(measured)))/(1+len(selected_shifts))),
              known_addition_recovered=added,missing_fraction=frac,
              coarse_unit_gain=f["guarantee"] if label=="bounded" else "",
              coarse_white_cost=f["white_sd"] if label=="bounded" else 1.,coarse_gap=f["gap"]))
    return out,null

if __name__=="__main__":prepare(Path(sys.argv[1]),Path(sys.argv[2]))
