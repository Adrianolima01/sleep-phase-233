"""Offline audit of the three original windows, using derived tables and Gram matrices.
Usage: python -B direct_check.py [FRESH_OUTPUT_DIR]
With no argument compare regenerated results with the distributed tables.
"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
import csv,json,sys,math
from pathlib import Path
import numpy as np
from itertools import product
if not __debug__:raise SystemExit('Run Python with assertions enabled')
HERE=Path(__file__).resolve().parent
SRC=HERE/'inputs'
MODELS=('F','Z','X','Y','A','B')
NAMES=('F','Z','D','X','Y','S')
SLEEP=['S1a','S1b','S2']
WT=np.array([.25,.25,.5])
RUN=np.arange(6,170)
assert len(RUN)==164
def collect(s):return list(csv.DictReader((SRC/(s+'.csv')).read_text(encoding='utf8').splitlines()))
def match(rows,**k):return [r for r in rows if all(r[tag]==str(value) for tag,value in k.items())]
def first(rows,**k):
    [item]=match(rows,**k)
    return item
def numbers(rows,field):return np.array([float(x[field]) for x in rows])
def check(a,b,tol=1e-8):np.testing.assert_allclose(a,b,rtol=tol,atol=tol)
def reduce(values):return WT@np.array(values)
def summarize(v):
    return dict(S1a=v[0],S1b=v[1],S2=v[2],S1=(v[0]+v[1])/2,mean=reduce(v))
def direction(k):
    if k in ('A','B'):return direction('Z')+(1 if k=='A' else -1)*direction('S')
    return np.eye(6)[NAMES.index(k)]
def partial(g,c,y,model,competitors):
    t=direction(model)
    if competitors:
        d=np.stack([direction(k) for k in competitors],axis=1)
        p=t-d@np.linalg.solve(d.T@g@d,d.T@g@t)
    else:p=t
    Q=p@g@p
    b=p@c
    assert Q>0
    return Q,b,b/Q,b*b/(Q*y)
def components(a):
    rows=[];details=[];context=[]
    for tag,keys in [('sleep',SLEEP),('awake',['R%02d'%(i+1) for i in range(12)])]:
        e=collect(tag+'_effects')
        for code in keys:
            g,c,y=[a[code+'_'+s] for s in ('G','cross','power')]
            # Verify every reported main and secondary projection in these tables.
            for r in match(e,window=code):
                l=['base','adjusted','strict'].index(r['level'])
                Q,b,beta,frac=partial(g[l],c[l],y[l],r['model'],'' if r['partial']=='none' else r['partial'])
                check([Q,beta[0],beta[1],beta[2],frac[0],frac[2],b[0]/np.sqrt(Q)],
                      [float(r[k]) for k in ('design_ss','beta','raw_angle','log_magnitude','phase_fraction','logmag_fraction','score_norm')])
                check(beta[3:]-beta[0],[float(r[k]) for k in ('plus06_recovered','minus06_recovered','deep06_recovered','plusZ06_recovered','motion_recovered')])
            for model in MODELS if tag=='sleep' else ('F','Z'):
                fit=[]
                for level in (1,2):
                    w,b,beta,frac=partial(g[level],c[level],y[level],model,'D')
                    power=y[level,0]-c[level,2,0]**2/g[level,2,2]
                    fit.append((w,b[0],beta,power))
                (q,u,v,ss),(q2,u2,v2,ss2)=fit
                assert q>q2>0 and ss>ss2>0
                assert (u-u2)**2<=(q-q2)*(ss-ss2)+1e-12
                plus=3 if model=='F' else 6
                item=dict(task=tag,window=code,model=model,standard=v[0],strict=v2[0],
                    opposite=int(v[0]*v2[0]<0),retained_fraction=q2/q,retained_phase_energy=ss2/ss,
                    cross_standard=u,cross_strict=u2,cross_removed=u-u2,removed_gain=(u-u2)/(q-q2),
                    strict_part_of_original=u2/q,removed_part_of_original=(u-u2)/q,
                    standard_addition=v[plus]-v[0] if model in ('F','Z') else '',
                    strict_addition=v2[plus]-v2[0] if model in ('F','Z') else '',
                    standard_angle=v[1],strict_angle=v2[1])
                check(item['standard'],item['strict_part_of_original']+item['removed_part_of_original'])
                rows.append(item)
            if tag=='sleep':
                # Two additional regressors sharing Z with opposite signs of the silent part.
                gn=g[1];cn=c[1]
                u=np.stack([direction(k) for k in 'XYZD'],axis=1)
                xyz=np.linalg.solve(u.T@gn@u,u.T@cn[:,0])
                for k,x in zip('XYZ',xyz[:3],strict=True):
                    check(x,float(first(collect('sleep_windows'),window=code)['axis_'+k]))
                for r in match(e,window=code,level='adjusted',partial='D'):
                    if r['model'] in ('F','Z','A','B'):
                        details.append(dict(window=code,model=r['model'],phase_fraction_ppm=1e6*float(r['phase_fraction']),
                        logmag_fraction_ppm=1e6*float(r['logmag_fraction'])))
    for tag in ('sleep','awake'):
        for m in ('F','Z'):
            x=[r for r in rows if r['task']==tag and r['model']==m]
            context.append(dict(task=tag,model=m,windows=len(x),opposite=sum(r['opposite'] for r in x),
                standard_positive_strict_negative=sum(r['standard']>0 and r['strict']<0 for r in x),
                median_retained=np.median(numbers(x,'retained_fraction')),
                median_strict_recovery=np.median(numbers(x,'strict_addition'))))
    return dict(spatial=rows,alignment=details,context=context)

def prediction(a,win):
    raw=collect('sleep_crossfit');scores=collect('sleep_prediction')
    out=[]
    for j,model in enumerate(('F','Z','cycle_F')):
        entries=[]
        for code in SLEEP:
            r=match(raw,window=code,model=model)
            assert len(r)==4
            folds=a[code+'_folds']
            for idx,(train,test) in enumerate(folds):
                # Independent train-only fit of the nested models.
                coords=np.array([j,3])
                f=np.linalg.solve(train[np.ix_(coords,coords)],train[coords,4])
                d=train[3,4]/train[3,3]
                base=np.eye(5)[4]-d*np.eye(5)[3]
                full=np.eye(5)[4]-f@np.eye(5)[coords]
                direction_fit=np.eye(5)[j]-(train[3,j]/train[3,3])*np.eye(5)[3]
                b=base@test@base
                v=[f[0],b,direction_fit@test@direction_fit,direction_fit@test@base,b-full@test@full]
                check(v,[float(r[idx][s]) for s in ('train_beta','base_sse','held_energy','held_cross','reduction')],2.e-7)
            sse=numbers(r,'base_sse').sum()
            def fixed(coef):
                return 1e6*(2*coef*numbers(r,'held_cross').sum()-coef**2*numbers(r,'held_energy').sum())/sse
            other=np.mean([float(w[{'F':'front','Z':'dist','cycle_F':'cycle'}[model]]) for w in win if w['window'][:2]!=code[:2]])
            vals=dict(cv_ppm=1e6*numbers(r,'reduction').sum()/sse,plus06_ppm=fixed(.60),minus06_ppm=fixed(-.60),other_ppm=fixed(other))
            row=first(scores,window=code,model=model)
            check(other,float(row['training_beta_other_people']))
            for label,x in vals.items():
                check(x,float(row[label]));check(x,float(first(win,window=code)[model+'_'+label]))
            entries.append(vals)
        for metric in entries[0]:out.append(dict(model=model,metric=metric,**summarize([x[metric] for x in entries])))
    return out

def make_profiles(a,win):
    x=collect('sleep_shifts');d=collect('sleep_distributed_shifts')
    b=np.empty((6,3,176));s=np.empty_like(b)
    lagrows=[]
    for j,w in enumerate(SLEEP):
        l=match(x,window=w)
        G=a[w+'_G'][1];c=a[w+'_cross'][1]
        z=a[w+'_lag']
        ss=z[:,0]-z[:,1]**2/G[2,2]
        xy=z[:,2]-z[:,1]*c[2,0]/G[2,2]
        check(xy/ss,numbers(l,'beta'));check(xy/np.sqrt(ss),numbers(l,'normalized'))
        i=[i for i,v in enumerate(l) if v['name'] in ('negative','positive')]
        h=z[i[1],4]-z[i[1],1]*z[i[0],1]/G[2,2]
        both=np.linalg.solve(np.array([[ss[i[0]],h],[h,ss[i[1]]]]),xy[i])
        check(both,[float(win[j][k]) for k in ('negative','positive')])
        for i,m in enumerate(MODELS):
            if m=='F':r=[first(l,name='roll'+str(n)) for n in range(175)]+[first(l,name='cycle')]
            else:
                r=match(d,window=w,model=m)
                assert [v['offset'] for v in r]==[str(n) for n in range(175)]+['cycle']
            b[i,j]=numbers(r,'beta');s[i,j]=numbers(r,'normalized')
            check(s[i,j],b[i,j]*np.sqrt(numbers(r,'energy' if i==0 else 'ss')))
            if i in (0,1,4,5):check(b[i,j,0],float(win[j][{0:'front',1:'dist',4:'dist_A',5:'dist_B'}[i]]))
    for lag in [-3000,-1000,-500,-250,-120,-60,-30,0,30,60,120,250,500,1000,3000]:
        lagrows.append(dict(ms=lag,**summarize([float(first(x,window=w,name='lag'+str(lag))['beta']) for w in SLEEP])))
    return b,s,lagrows

def distribution(mat):
    """Columns share a window offset across all candidates. Never shuffle across people."""
    return ((mat[:,0,:,None,None]+mat[:,1,None,:,None])*.25+mat[:,2,None,None,:]*.5).reshape(len(mat),-1)
def tails(which,arr):
    sel=arr[:,:,RUN]
    obs=arr[:,:,0]@WT;cyc=arr[:,:,-1]@WT
    ref=distribution(sel)
    count=ref.shape[1]
    assert count==4410944
    sd=ref.std(axis=1)
    check(sd,np.sqrt((sel.var(axis=2)*WT**2).sum(1)))
    check(ref.mean(axis=1),sel.mean(axis=2)@WT)
    standard=np.abs(obs)/sd
    # Two-sided comparisons protect against choosing the reconstruction polarity after observing the scans.
    ab=np.abs(ref);del ref
    extreme=np.quantile(ab,.95,axis=1)
    above=(ab>=np.abs(obs[:,None])).sum(axis=1)
    ab/=sd[:,None]
    maximum=ab.max(axis=0)
    advantage=ab[1]-np.maximum(ab[2],ab[3])
    observed=standard[1]-max(standard[2],standard[3])
    out=[]
    for i,model in enumerate(MODELS):
        out.append(dict(metric=which,model=model,**summarize(arr[i,:,0]),cycle=cyc[i],shift_sd=sd[i],
           absolute95=extreme[i],extreme_count=int(above[i]),combinations=count,absolute_fraction=above[i]/count,
           scaled_absolute=standard[i],six_max_fraction=np.mean(maximum>=standard[i])))
    return out,dict(metric=which,observed_axis_advantage=observed,
                   fraction_with_equal_or_greater_advantage=np.mean(advantage>=observed),
                   zero_delay_Z_exceeds_X_and_Y=bool(observed>0))
def original_screen(b,win,mean):
    q=collect('sleep_quality')
    rng=np.random.default_rng(233147)
    shifts=np.array([rng.choice(x[RUN],size=50000) for x in b[0]])
    threshold=np.quantile(abs(WT@shifts),.95)
    assert [v['window'] for v in q]==SLEEP and sum(int(v['n_increments']) for v in q)==525
    agree=np.sign([numbers(win,'front')[:2].mean(),numbers(win,'front')[-1]])
    other=numbers(win,'F_other_ppm')
    criteria=dict(valid_increments=all(float(v['invalid_fraction'])<=.01 for v in q),
        paired_recovery=all(.48<=float(v['added'])<=.72 and -.72<=float(v['negative_added'])<=-.48 for v in win),
        agreement=bool(agree[0]==agree[1]!=0),exceeds_absolute_shift_threshold=bool(abs(mean['front'])>threshold),
        exceeds_abs_cycle=bool(abs(mean['front'])>abs(mean['cycle'])),
        improves_held_blocks=bool(mean['F_cv_ppm']>0),
        beats_cycle_held=bool(mean['F_cv_ppm']>mean['cycle_F_cv_ppm']),
        improves_from_other_in_each=bool(other[0:2].mean()>0 and other[2]>0))
    return dict(criteria=criteria,shift_abs_95=threshold,passed=all(criteria.values()))
def tables():
    win=collect('sleep_windows')
    assert [v['window'] for v in win]==SLEEP
    source=json.loads((SRC/'source_record.json').read_bytes())
    means={k:float(reduce(numbers(win,k))) for k in list(win[0])[1:]}
    for k,v in means.items():check(v,source['original_equal_person_mean'][k])
    with np.load(SRC/'statistics.npz',allow_pickle=False) as a:
        out=components(a)
        out['held_predictions']=prediction(a,win)
        b,s,out['lags']=make_profiles(a,win)
    decision=original_screen(b,win,means)
    original=source['original_decision']
    check(original['shift_abs_95'],decision['shift_abs_95'])
    assert decision['criteria']==original['criteria'] and decision['passed']==original['passed']==False
    out['timing']=[];out['axes']=[]
    for name,arr in [('slope',b),('projection',s)]:
        rows,r=tails(name,arr)
        out['timing'].extend(rows);out['axes'].append(r)
    out['measurements']=[dict(variable=k,**summarize(numbers(win,k))) for k in means]
    out['criteria']=[dict(criterion=k,met=v) for k,v in decision['criteria'].items()]
    assert abs(out['timing'][0]['absolute_fraction']-.23580054518941976)<1e-12
    print('Original screen reproduced, 525 increments and 36 train/test comparisons checked.')
    print('Six candidates evaluated at all 4,410,944 allowed combinations using two normalizations.')
    return out

def write_or_verify(tables,dest=None):
    if dest:dest.mkdir(parents=True,exist_ok=False)
    for title,rows in tables.items():
        if dest:
            with (dest/(title+'.csv')).open('x',newline='',encoding='utf8') as h:
                w=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator='\n')
                w.writeheader();w.writerows(rows)
        else:
            path=HERE/'measured'/ (title+'.csv')
            archived=list(csv.DictReader(path.read_text(encoding='utf8').splitlines()))
            for x,y in zip(rows,archived,strict=True):
                assert list(x)==list(y)
                for k,v in x.items():
                    if isinstance(v,(str,bool)):assert str(v)==y[k],k
                    else:check(v,float(y[k]),1.e-8)
def selftest():
    rng=np.random.default_rng(7831)
    x=rng.normal(size=(6,3,7))
    expected=np.stack([x[:,0,i]/4+x[:,1,j]/4+x[:,2,k]/2 for i,j,k in product(range(7),repeat=3)],axis=1)
    check(distribution(x),expected)
    # Explicit projectors confirm the nested sum-of-products identity, including a re-estimated deep term.
    n=120;a=rng.normal(size=(n,5));d,x,y=rng.normal(size=(3,n))
    def P(H):return np.eye(n)-H@np.linalg.pinv(H)
    p=P(np.c_[a[:,:2],d]);q=P(np.c_[a,d])
    check(p@q,q);check((p-q)@(p-q),p-q)
    check((p@x)@(p@y)-(q@x)@(q@y),((p-q)@x)@((p-q)@y))
    check((q@x)@(q@(y+.6*x))/((q@x)@(q@x))-(q@x)@(q@y)/((q@x)@(q@x)),.60)
    print('Exhaustive small-grid enumeration, nested residuals and known additions checked.')

if __name__=='__main__':
    if len(sys.argv)>2:raise SystemExit(__doc__)
    selftest()
    write_or_verify(tables(),Path(sys.argv[1]) if len(sys.argv)==2 else None)
    print('Direct comparison checks complete.')
