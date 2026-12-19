"""Offline reproducibility and cross-checks. Requires NumPy, no recordings."""
from pathlib import Path
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import hashlib,json,csv,math
import numpy as np
import direct_check as dc
import direction_check as orient
if not __debug__:raise SystemExit('Enable Python assertions')
ROOT=Path(__file__).resolve().parent
def check(a,b,tol=2.e-7):np.testing.assert_allclose(a,b,rtol=tol,atol=tol)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def mean(x):return .5*(.5*(x[0]+x[1])+x[2])
def values(f):return list(csv.DictReader(f.read_text(encoding='utf8').splitlines()))
def claim_checks(result):
    table=result['timing']
    profile=dc.collect('sleep_distributed_shifts')
    shift=dc.collect('sleep_shifts')
    w=dc.collect('sleep_windows')
    with np.load(dc.SRC/'statistics.npz',allow_pickle=False) as a:
        b,s,lags=dc.make_profiles(a,w)
    # Recount tails with a sorted convolution of the first two windows,
    # avoiding a mesh of three shifts. Repeat the six-way maximum in slabs.
    for label,xx in [('slope',b),('projection',s)]:
        stats=[r for r in table if r['metric']==label]
        dat=xx[:,:,6:170]
        y=mean(xx[:,:,0].T)
        scale=np.sqrt((dat[:,0].var(1)+dat[:,1].var(1)+4*dat[:,2].var(1))/16.)
        for j,r in enumerate(stats):
            t=abs(y[j])
            first=np.sort(np.add.outer(dat[j,0],dat[j,1]).ravel()/4)
            lower=np.searchsorted(first,-t-dat[j,2]/2,'right')
            upper=len(first)-np.searchsorted(first,t-dat[j,2]/2,'left')
            assert int(sum(lower+upper))==r['extreme_count']
        count=np.zeros(6,dtype=int)
        for k in range(164):
            scores=np.abs((dat[:,0,:,None]+dat[:,1,None,:]+2*dat[:,2,k,None,None])/(4*scale[:,None,None]))
            m=scores.max(0)
            count+=[np.count_nonzero(m>=abs(u)) for u in y/scale]
        check(count/164**3,[r['six_max_fraction'] for r in stats],tol=1.e-12)
    assert sum(abs(r['mean'])>abs(lags[7]['mean']) for r in lags)==6
    assert lags[7]['ms']==0
    proj=[q for q in result['spatial'] if q['task']=='sleep' and q['model']=='Z']
    assert [q['window'] for q in proj]==dc.SLEEP
    for a in proj:
        assert a['standard']>0>a['strict'] and a['standard_angle']>0>a['strict_angle']
        assert .83<a['retained_fraction']<.90
        assert .594<a['strict_addition']<.600
    for name,val in [('standard',15.79402285483127),('strict',-3.1435006347288237),
            ('strict_part_of_original',-2.7590442070096457),('removed_part_of_original',18.553067061840917)]:
        check(mean([q[name] for q in proj]),val)
    z=dc.first(table,model='Z',metric='slope')
    check([z['absolute_fraction'],z['six_max_fraction']],[.027196899348529476,.1306922055686946])
    assert z['extreme_count']==119964
    print('All timing fractions, the nested projection and the secondary sign comparisons passed.')
def direction_audit():
    """Reconstruct synthetic sufficient rows with a Cholesky factor.
    Refit the nuisance coefficients directly under fixed slopes, without
    using partial-regression formulas or the joint normal equations.
    """
    orient.test()
    result=orient.tables()
    dc.write_or_verify(result)
    full=result['direction']
    transfers=result['direction_transfer']
    with np.load(dc.SRC/'statistics.npz',allow_pickle=False) as af:
        for task,ids in [('sleep',dc.SLEEP),('awake',['R%02d'%j for j in range(1,13)])]:
            for idx,tag in [(1,'adjusted'),(2,'strict')]:
                for code in ids:
                    g,h,y=[af[code+'_'+n][idx] for n in ('G','cross','power')]
                    for outcome,col in [('phase',0),('angle',1),('logmag',2),('addition',6)]:
                        Gram=np.block([[g,h[:,col:col+1]],[h[:,col:col+1].T,y[col,None,None]]])
                        scale=np.sqrt(Gram.diagonal())
                        raw=np.linalg.cholesky(Gram/np.outer(scale,scale)).T*scale
                        check(raw.T@raw,Gram)
                        def design(name):
                            return raw[:,[dc.NAMES.index(k) for k in name]]
                        def err(cols,b):
                            M=design(cols)
                            return np.linalg.norm(b-M@np.linalg.lstsq(M,b,rcond=None)[0])**2
                        b=raw[:,-1]
                        base=err('D',b)
                        total=err('XYZD',b)
                        coef=np.linalg.lstsq(design('XYZD'),b,rcond=None)[0]
                        for i,ax in enumerate('XYZ'):
                            row=dc.first(full,task=task,window=code,level=tag,axis=ax)
                            if col==6:
                                check(coef[i]-row['phase'],row['plusZ_gain'])
                                continue
                            reduced='XYZD'.replace(ax,'')
                            orig=err(reduced,b)
                            check([coef[i],1.e6*(orig-total)/base],[row[outcome],row[outcome+'_ppm']])
                            if task=='sleep' and col<2:
                                other=np.mean([q[outcome] for q in dc.match(full,task=task,level=tag,axis=ax)
                                               if q['window'][:2]!=code[:2]])
                                for case,val in [('other',other),('plus06',.60),('minus06',-.60)]:
                                    r=dc.first(transfers,axis=ax,level=tag,outcome=outcome,method=case)
                                    new=err(reduced,b-val*design(ax)[:,0])
                                    check([r['applied_to_'+code[:2]],r[code]],[val,1.e6*(orig-new)/base])
    for tag,expected in [('adjusted',[12.08588450,.16926717,5.67926395]),('strict',[1.25737330,3.72038373,.34409947])]:
        row=dc.first(result['direction_comparison'],task='sleep',level=tag,person='both',outcome='phase')
        check([row[k+'_ppm'] for k in 'XYZ'],expected)
        for person in ('S1','S2'):
            assert not dc.first(result['direction_comparison'],task='sleep',level=tag,person=person,outcome='phase')['Z_beats_both']
        r=dc.first(transfers,axis='Z',level=tag,outcome='phase',method='plus06')
        assert all(r[k]*(1 if tag=='adjusted' else -1)>0 for k in dc.SLEEP)
    print('Checked direction, fixed slopes and coefficient transfer by fitting reconstructed rows.')
def sym(a):return (a+a.T)/2
def root(a,inverse=False):
    d,q=np.linalg.eigh(sym(a))
    assert d.min()>0
    return (q*(d**(-.5 if inverse else .5)))@q.T
def source_checks():
    folder=ROOT/'source'
    metrics=values(folder/'source_metrics.csv')
    cases=values(folder/'source_limits.csv')
    assert len(metrics)==416 and len(cases)==104
    assert len({v['participant'] for v in cases})==14
    stats=json.loads((folder/'source_quality.json').read_bytes())
    assert stats['retained_vertices']==19980 and stats['retained_triangles']==39326
    with np.load(folder/'source_matrices.npz',allow_pickle=False) as z:
        J=z['reference'];I=np.eye(55)
        jinv=root(J,True)
        def restore(v):
            x=np.zeros((55,55));x[np.tril_indices(55)]=v
            return x+x.T-np.diag(np.diag(x))
        for mm in (0,5,10,20):
            assert stats['length_'+str(mm)]['riesz_error']<1.e-8
            assert stats['length_'+str(mm)]['constraint_error']<1.e-8
            t=(.001*mm)**2
            bank=z['d'+str(mm)]
            assert bank.shape==(52,2,1540)
            for row in dc.match(metrics,length_mm=mm):
                i=2*(int(row['window'][1:])-1)+int(row['filter']=='bounded')
                A,H=map(restore,bank[i]);r=int(row['limit'])
                R=root(I+t*r*r*J)
                T=sym(R@(A+t*H)@R)
                K=sym(R@root(T,True)@R)
                area=np.linalg.eigvalsh(sym(K@A@K))[-1]**.5
                gradient=np.linalg.eigvalsh(sym(jinv@K@H@K@jinv))[-1]**.5
                gain=np.trace(root(T))
                scale=max(1.,area,gradient/r)*(1+2.e-9)
                check([gain,np.trace((A+t*H)@K),1-gain/scale,area/scale,gradient/scale],
                    [1-float(row['lower_bound']),gain,float(row['feasible_gain']),float(row['area']),float(row['gradient'])])
                assert area/scale<=1+1.e-8 and gradient/scale<=r+1.e-8
    for item in cases:
        chosen=dc.match(metrics,window=item['window'],filter=item['filter'],limit=item['limit'])
        assert len(chosen)==4
        lo=max(float(c['lower_bound']) for c in chosen)
        hi=min(float(c['feasible_gain']) for c in chosen)
        check([lo,hi],[float(item['lower']),float(item['upper'])])
        assert lo<hi+1.e-7 and item['status']==('protected' if lo>1.e-6 else 'reversible' if hi< -1.e-6 else 'unresolved')
    for tag,limit,positive,negative in [('ordinary',1,0,26),('ordinary',2,0,26),('bounded',1,26,0),('bounded',2,0,24)]:
        rows=dc.match(cases,filter=tag,limit=limit)
        assert len(rows)==26
        assert sum(r['status']=='protected' for r in rows)==positive
        assert sum(r['status']=='reversible' for r in rows)==negative
    print('416 supplementary bounds independently reconstructed from small matrix products.')
if __name__=='__main__':
    checks=ROOT/'SHA256SUMS.txt'
    if not checks.is_file():raise SystemExit('Missing SHA256SUMS.txt. Use a complete copy of this release.')
    verified=set()
    for line in checks.read_text(encoding='utf-8').splitlines():
        digest,name=line.split('  ',1)
        p=(ROOT/name).resolve()
        assert p.is_relative_to(ROOT) and p not in verified and sha(p)==digest,name
        verified.add(p)
    assert {ROOT/'verify.py', ROOT/'inputs'/'statistics.npz', ROOT/'measured'/'timing.csv'} <= verified
    print(f'Package hashes passed for {len(verified)} files.')
    import figure
    assert (ROOT/'results.svg').read_text(encoding='utf8')==figure.render()
    record=json.loads((ROOT/'provenance/order.json').read_bytes())
    origin=json.loads((ROOT/'inputs/source_record.json').read_bytes())
    assert record['freeze_sha256']==origin['source_freeze_sha256']
    assert record['acquisition_receipt_sha256']==origin['project_hashes_checked']['direct/results/acquisition.json']
    assert record['plan_frozen_utc'] < record['acquisition_started_utc']
    assert len(record['files_included'])==5
    for name,digest in record['files_included'].items():
        item=(ROOT/name).resolve()
        assert item.is_relative_to(ROOT/'provenance'/'frozen') and sha(item)==digest
    print('Figure, local timestamps and the five original analysis files cross-checked.')
    dc.selftest()
    data=dc.tables()
    dc.write_or_verify(data)
    claim_checks(data)
    direction_audit()
    source_checks()
    import review_check
    review_check.run()
    print('Verified using aggregate statistics only.')
