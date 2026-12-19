"""Make a compact, de-identified set of analysis summaries from the verified Phase233 folder.
No recordings, signal waveforms, acquisition times, system paths or original subject names are copied.
Usage: python -B extract.py PATH_TO_PHASE233 NEW_FOLDER
"""
from pathlib import Path
import csv, sys, hashlib, json
if len(sys.argv)!=3 or not __debug__:raise SystemExit(__doc__)
base,out=map(lambda x:Path(x).resolve(),sys.argv[1:])
assert not out.exists() and not out.is_relative_to(base)
manifest={v.split('  ',1)[1]:v.split('  ',1)[0] for v in (base/'SHA256SUMS.txt').read_text().splitlines()}
ack={}
def get(f):
    file=base/f
    h=hashlib.sha256(file.read_bytes()).hexdigest()
    assert manifest[f]==h
    ack[f]=h
    return file
def read(f):return json.loads(get(f).read_bytes())
lock=read('direct/freeze.json')
assert ack['direct/freeze.json']=='8a1365392f9630c8fa52e10e0e2709d7a78aa5b068928ad4ae7efa4e7e5c91de'
for path,h in lock['artifacts'].items():
    assert hashlib.sha256((base/path).read_bytes()).hexdigest()==h
receipt=read('direct/results/acquisition.json')
assert receipt['frozen_utc']==lock['frozen_utc']<receipt['started_utc']
assert receipt['freeze_sha256']==ack['direct/freeze.json']
def rows(task,name):
    with get('direct/'+task+'/'+name+'.csv').open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))
out.mkdir(parents=True)
def table(name,values):
    with (out/name).open('x',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(values[0]),lineterminator='\n')
        w.writeheader();w.writerows(values)
import numpy as np
mini={}
for task in ('results','controls'):
    sleep=task=='results'
    src=rows(task,'windows')
    assert len(src)==(3 if sleep else 12)
    keys=['S1a','S1b','S2'] if sleep else ['R%02d'%(i+1) for i in range(12)]
    labels={r['run_id']:k for r,k in zip(src,keys,strict=True)}
    persons=[r['person'] for r in src]
    if sleep:
        assert list(labels)==[r['run_id'] for r in lock['approved']]
        assert persons[0]==persons[1]!=persons[2]
    else:assert len(set(persons))==12
    with np.load(get('direct/'+task+'/sufficient.npz'),allow_pickle=False) as archive:
        for rid,code in labels.items():
            tag='w'+rid.split('acq-')[-1]+'_'
            for k in (('G','cross','power','folds','lag') if sleep else ('G','cross','power')):
                mini[code+'_'+k]=archive[tag+k]
    for name in (('windows','effects','distributed_shifts','shifts','crossfit','prediction','quality','sparse') if sleep else ('effects',)):
        data=[]
        for row in rows(task,name):
            if not sleep and (row['model'] not in ('F','Z') or row['partial']!='D' or row['level']=='base'):continue
            trimmed={k:v for k,v in row.items() if k not in ('run_id','person','source')}
            data.append(dict(window=labels[row['run_id']],**trimmed))
        table(('sleep_' if sleep else 'awake_')+name+'.csv',data)
np.savez_compressed(out/'statistics.npz',**mini)
info={'original_decision':read('direct/results/decision.json'),'original_equal_person_mean':
    read('direct/results/summary.json')['equal_person_mean'],'source_freeze_sha256':ack['direct/freeze.json'],
    'project_hashes_checked':ack,'local_order_checked':True}
(out/'source_record.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf8',newline='\n')
for p in out.glob('*'):
    assert b'sub-0' not in p.read_bytes()
print('Verified the local analysis record and exported aggregate statistics only.')
