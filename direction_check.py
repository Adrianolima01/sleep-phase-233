"""Retrospective orientation diagnostic from already released cross-products.
Usage: python -B direction_check.py [NEW_OUTPUT_FOLDER]
"""
from pathlib import Path
import sys
import direct_check as dc
import numpy as np
if not __debug__:raise SystemExit('Enable Python assertions')
NAMES='DXYZ'
IDX=[dc.NAMES.index(k) for k in NAMES]
def joint(g,h,y):
    # For each axis j, fit on all terms and again on the other three.
    # Use a common denominator for every drop within a window and outcome.
    g=g[np.ix_(IDX,IDX)]
    h=h[IDX,:]
    s=np.sqrt(np.diag(g))
    corr=g/np.outer(s,s)
    assert np.linalg.cond(corr)<1.e6
    fit=np.linalg.solve(corr,h/s[:,None])/s[:,None]
    base=y-h[0,:]**2/g[0,0]
    resid=y-np.sum(h*fit,axis=0)
    assert np.all(resid>0) and np.all(base>=resid-1.e-8)
    rows={}
    for j,name in enumerate(NAMES[1:],1):
        others=np.delete(np.arange(4),j)
        go=g[np.ix_(others,others)]
        without=y-np.sum(h[others]*np.linalg.solve(go,h[others]),axis=0)
        ppm=(without-resid)*1.e6/base
        e=1/np.linalg.inv(g)[j,j]
        dc.check(ppm,1.e6*fit[j]**2*e/base,tol=2.e-7)
        assert np.min(ppm)>=-1.e-7
        rows[name]=dict(phase=fit[j,0],angle=fit[j,1],logmag=fit[j,2],
           phase_ppm=ppm[0],angle_ppm=ppm[1],logmag_ppm=ppm[2],
           plusZ_gain=fit[j,6]-fit[j,0],unique_fraction=e/g[j,j])
    return rows
def transfer(archive,level,tag,records):
    out=[]
    for name in 'XYZ':
        controls=NAMES.replace(name,'')
        for outcome,col in [('phase',0),('angle',1)]:
            slopes=[r[name][outcome] for r in records]
            other=[slopes[2],slopes[2],(slopes[0]+slopes[1])/2]
            amt=[]
            for j,label in enumerate(dc.SLEEP):
                g,h,y=[archive[label+'_'+k][level] for k in ('G','cross','power')]
                base=y[col]-h[2,col]**2/g[2,2]
                e,u,b,_=dc.partial(g,h,y,name,controls)
                dc.check(b[col],slopes[j])
                dc.check(u[col]**2/e*1.e6/base,records[j][name][outcome+'_ppm'],2.e-7)
                amt.append((e,u[col],base))
            for label,coef in [('other',other),('plus06',[.60]*3),('minus06',[-.60]*3)]:
                scores=[1.e6*(2*c*u-c*c*e)/v for c,(e,u,v) in zip(coef,amt,strict=True)]
                if label=='other' and col==0:
                    bound=np.array([r[name]['phase_ppm'] for r in records])
                    assert np.all(np.array(scores)<=bound+1.e-7)
                out.append(dict(level=tag,axis=name,outcome=outcome,method=label,
                                applied_to_S1=coef[0],applied_to_S2=coef[2],**dc.summarize(scores)))
    return out
def tables():
    rows=[];summary=[];transfers=[]
    with np.load(dc.SRC/'statistics.npz',allow_pickle=False) as a:
        original=dc.collect('sleep_effects')
        for task,labels in [('sleep',dc.SLEEP),('awake',['R%02d'%i for i in range(1,13)])]:
            for level,tag in [(1,'adjusted'),(2,'strict')]:
                records=[]
                for label in labels:
                    metrics=joint(*[a[label+'_'+item][level] for item in ('G','cross','power')])
                    for name,d in metrics.items():
                        if task=='sleep':
                            before=dc.first(original,window=label,level=tag,model=name,partial=NAMES.replace(name,''))
                            dc.check([d['phase'],d['angle'],d['logmag'],d['plusZ_gain'],d['unique_fraction']],
                               [float(before[k]) for k in ('beta','raw_angle','log_magnitude','plusZ06_recovered','retained')])
                        rows.append(dict(task=task,window=label,level=tag,axis=name,**d))
                    records.append(metrics)
                if task=='sleep':transfers.extend(transfer(a,level,tag,records))
                group={'S1':[.5,.5,0.],'S2':[0.,0.,1.],'both':dc.WT} if task=='sleep' else {'awake_mean':np.full(12,1/12)}
                for outcome in ['phase','angle','logmag']:
                    score=np.array([[r[k][outcome+'_ppm'] for k in 'XYZ'] for r in records])
                    for key,w in group.items():
                        x,y,z=np.array(w)@score
                        summary.append(dict(task=task,level=tag,person=key,outcome=outcome,
                               X_ppm=x,Y_ppm=y,Z_ppm=z,Z_minus_larger_control_ppm=z-max(x,y),
                               Z_beats_both=bool(z>max(x,y)),windows_with_Z_first=int(np.sum(
                               (score[:,2]>score[:,:2].max(1)) & (np.array(w)>0)))))
    return dict(direction=rows,direction_comparison=summary,direction_transfer=transfers)
def test():
    r=np.random.default_rng(233)
    a=r.normal(size=(300,6))
    a[:,3]=.7*a[:,1]+.3*a[:,3]
    y=r.normal(size=(300,8))
    y[:,6]=y[:,0]+.60*a[:,1]
    v=joint(a.T@a,a.T@y,np.sum(y*y,axis=0))
    dc.check([v[k]['plusZ_gain'] for k in 'XYZ'],[0.,0.,.6])
    # Solve it on individual rows to check the drop in squared error and the axis names.
    def err(ls):
        b=a[:,[dc.NAMES.index(t) for t in ls]]
        p=y-b@np.linalg.lstsq(b,y,rcond=None)[0]
        return (p*p).sum(0)
    for name in 'XYZ':
        drop=1.e6*(err(NAMES.replace(name,''))-err(NAMES))/err('D')
        dc.check(drop[:3],[v[name][o+'_ppm'] for o in ('phase','angle','logmag')])
    print('Joint direction check passed on known raw rows, including an added Z component.')
if __name__=='__main__':
    if len(sys.argv)>2:raise SystemExit(__doc__)
    test()
    result=tables()
    dc.write_or_verify(result,Path(sys.argv[1]) if len(sys.argv)==2 else None)
    print('Joint direction diagnostic complete.')
