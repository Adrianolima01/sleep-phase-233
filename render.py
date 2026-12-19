"""Render a five-page review draft. Windows Segoe UI, Georgia and ReportLab 4.4.9."""
from pathlib import Path
import csv,sys,statistics,json
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.utils import simpleSplit
root=Path(__file__).resolve().parent
dest=Path(sys.argv[1]).resolve()
if dest.exists() or dest.suffix.lower()!='.pdf':raise ValueError('Use a fresh target PDF')
dest.parent.mkdir(parents=True,exist_ok=True)
for short,font in dict(R='segoeui',M='seguisb',B='segoeuib',G='georgia',GB='georgiab',I='georgiai',N='consola').items():
    pdfmetrics.registerFont(TTFont(short,str(Path('C:/Windows/Fonts')/(font+'.ttf'))))
W,H=612,820
L,E=42,570
ink='#102F3C';muted='#395462';gray='#4F6770';faint='#D1DDDC'
teal='#006C61';mint='#E3F3ED';rust='#AE3F22';peach='#F9E9E2';paper='#FDFCF9';cloud='#EDF2F2';navy='#0D303B';white='#FFFFFF'
c=canvas.Canvas(str(dest),pagesize=(W,H),invariant=1,pageCompression=1)
c.setTitle('Does sleep EEG predict MRI phase at the same moment?')
c.setSubject('An exploratory response to Claude Conjecture 233 using two sleepers')
c.setAuthor('Adriano Lima')
c.setCreator('Phase 233 project, ReportLab')
c.setDateFormatter(lambda *args:'D:20261219')
def tab(k):return list(csv.DictReader((root/'measured'/(k+'.csv')).read_text(encoding='utf8').splitlines()))
def get(k,**kw):
    [r]=[v for v in tab(k) if all(v[i]==str(j) for i,j in kw.items())]
    return r
def metric(k):return float(get('measurements',variable=k)['mean'])
def mean(x):return .25*x[0]+.25*x[1]+.5*x[2]
def s(v,n=2):return f'{v:+.{n}f}'
def pct(v,n=2):return f'{float(v)*100:.{n}f}%'
def rect(x,y,w,h,color):
    c.setFillColor(HexColor(color));c.rect(x,H-y-h,w,h,stroke=0,fill=1)
def ln(x,y,a,b,col=faint,wd=.7,dash=()):
    c.setStrokeColor(HexColor(col));c.setLineWidth(wd);c.setDash(list(dash));c.line(x,H-y,a,H-b);c.setDash([])
def dot(x,y,r,color,ring=None):
    c.setFillColor(HexColor(color))
    if ring:c.setStrokeColor(HexColor(ring));c.setLineWidth(1.2)
    c.circle(x,H-y,r,fill=1,stroke=int(bool(ring)))
def txt(x,y,val,sz=10,font='R',color=ink,align='left',limit=None):
    val=str(val);w=pdfmetrics.stringWidth(val,font,sz)
    x0=x-w*{'left':0,'center':.5,'right':1}[align]
    if x0<14 or x0+w>W-14 or (limit and w>limit+.1):print('Check width',page,y,round(w,1),limit,val)
    c.setFont(font,sz);c.setFillColor(HexColor(color));c.drawString(x0,H-y,val)
    return w
def para(y,val,x=L,w=528,sz=10.9,lead=15.1,font='R',color=muted,stop=999):
    lines=simpleSplit(val,font,sz,w)
    for j,r in enumerate(lines):txt(x,y+j*lead,r,sz,font,color,limit=w)
    bottom=y+(len(lines)-1)*lead
    if bottom>stop+.2:print('Check height',page,bottom,stop,val[:65])
    return bottom
def link(x,y,val,url,sz=9.3,limit=None):
    w=txt(x,y,val,sz,'M',teal,limit=limit)
    ln(x,y+2,x+w,y+2,'#9DC9C0',.45)
    c.linkURL(url,(x,H-y-3,x+w,H-y+sz+1),relative=0,thickness=0)
    return w
def start(i,word):
    global page
    page=i
    rect(0,0,W,H,paper);rect(0,0,W,5,teal)
    txt(L,34,'PHASE 233    /    RESEARCH RESPONSE',8.8,'B',teal)
    txt(E,34,word,8.8,'M',gray,'right')
    ln(L,45,E,45)
    ln(L,778,E,778)
    txt(L,797,'ADRIANO LIMA    /    REVIEW DRAFT    /    19 DEC 2026',8.2,'B',gray)
    txt(E,797,f'CLAUDE CONJECTURE #233       {i} / 5',8.2,'B',gray,'right')
def title(y,val,sz=23.3):txt(L,y,val,sz,'G',ink,limit=528)
def heading(y,val):txt(L,y,val,15.4,'G',ink,limit=528)
def mini(y,val,x=L,color=teal):txt(x,y,val,8.5,'B',color)
def foot(y,val,stop):para(y,val,sz=9.05,lead=12.7,color=gray,stop=stop)
def box(y,h,label,body,bright=False):
    rect(L,y,528,h,mint if bright else cloud)
    rect(L,y,3,h,teal if bright else ink)
    mini(y+17,label,L+14,teal if bright else ink)
    para(y+35,body,L+14,499,10.5,14.1,'R',ink,y+h-8)
def table(y,head,cells,xs,step=25):
    rect(L,y,528,23,navy)
    for j,(loc,h) in enumerate(zip(xs,head)):txt(loc,y+15,h,8.65,'M',white,'right' if j else 'left',None if not j else loc-xs[j-1]-5)
    for i,row in enumerate(cells):
        yy=y+23+step*i
        if i%2==0:rect(L,yy,528,step,cloud)
        for j,(loc,v) in enumerate(zip(xs,row)):
            color=ink
            if j and str(v).startswith('+'):color=teal
            if j and str(v).startswith('-'):color=rust
            txt(loc,yy+step/2+3.5,v,9.95 if j else 10.0,'N' if j else 'M',color,'right' if j else 'left')
    ln(L,y+23+step*len(cells),E,y+23+step*len(cells))
def end():c.showPage()

start(1,'01    /    THE DIRECT TEST')
title(82,'Does sleep EEG predict MRI phase',26.4)
title(113,'at the same moment?',26.4)
para(140,'The frontal model failed our timing and prediction checks. A second model showed a small association, but its sign changed when we removed more spatial variation. We cannot yet tell whether neuronal currents caused it.',sz=12.0,lead=16.6,font='M',color=ink,stop=178)
heading(207,'What the conjecture predicts')
para(228,'Magnetic fields from slow waves of neuronal current may shift MRI phase as the waves occur. The slope measures how strongly phase tracks the predicted field. In 15 sleepers, #233 reports 0.59 at the same moment and 0.01 after swapping EEG across similar heartbeat and breathing cycles [1]. Our model and estimator differ, so the slopes are on different scales.',stop=286)
heading(312,'The frontal prediction failed three checks')
para(333,'We fixed three 10-minute non-REM windows from two people in the same dataset before reading their sleep phase [2]. The first 24 volumes per window set the mask and weights. We tested 525 changes over 26.25 minutes, giving each person half the weight.',stop=368)
front=get('timing',metric='slope',model='F')
cut=json.loads((root/'inputs/source_record.json').read_text())['original_decision']['shift_abs_95']
table(386,['Check','Observed','Required for the screen'],[
    ['Absolute frontal slope',f"{abs(metric('front')):.2f}",f'Above {cut:.2f} from shifted EEG'],
    ['Same moment vs matched swap',f"{abs(metric('front')):.2f}",f"Above {abs(metric('cycle')):.2f} for the swap"],
    ['Held-out squared error',f"{abs(metric('F_cv_ppm')):.2f} ppm higher",'Lower than the baseline']
    ],[52,340,560],24)
foot(498,'The signed frontal slope was -10.86. The matched swap gave -15.98. The two people agreed in sign. Training the frontal coefficient on the other person improved prediction in both. The rule required all checks to pass.',519)
heading(552,'Zero delay ranked seventh out of 15 by absolute slope')
lags=tab('lags')
zero=659
for v in (0,10,20,30):
    yy=zero-v*2.85
    ln(66,yy,565,yy,gray if v==0 else faint,.65)
    txt(57,yy+3,str(v),8.2,'N',gray,'right')
for i,r in enumerate(lags):
    xx=81+i*33.35;v=abs(float(r['mean']));h=2.85*v
    selected=r['ms']=='0'
    rect(xx-7.5,zero-h,15,h,rust if selected else '#618B91')
    txt(xx,zero+16,r['ms'],8.4,'N',rust if selected else gray,'center')
    if selected or v>25:txt(xx,zero-h-5,f'{v:.2f}',8.1,'M',rust if selected else ink,'center')
txt(316,691,'EEG offset from nominal slice timing (ms)    /    tested offsets equally spaced on the page',8.3,'M',gray,'center')
para(715,'Across 4,410,944 combinations of larger time shifts, 23.58% gave an absolute frontal slope at least this large. These comparisons describe two sleepers. They cannot establish a population effect or identify the delay of a biological process.',sz=10.4,lead=14.5,stop=760)
end()

start(2,'02    /    THE SECONDARY RESULT')
title(81,'The 56-channel association changes sign',22.8)
para(107,'The distributed model used 56 scalp electrodes to predict the field along the nominal scanner axis. In the standard analysis, its slope was positive in every sleep window. With a stricter spatial adjustment, it was negative in every window.',sz=11.7,lead=16.2,font='M',color=ink,stop=153)
heading(180,'Same recordings, same EEG, different spatial controls')
mini(202,'WINDOW')
mini(202,'PHASE SLOPE',146)
mini(202,'ENERGY KEPT',498)
zrows=[r for r in tab('spatial') if r['task']=='sleep' and r['model']=='Z']
def xmap(v):return 204+v*5.78
for q in (0,10,20,30,40):
    ln(xmap(q),216,xmap(q),323,gray if q==0 else faint,.8)
    txt(xmap(q),335,str(q),8.5,'N',gray,'center')
for i,(name,row) in enumerate(zip(['Sleeper 1, first','Sleeper 1, second','Sleeper 2'],zrows)):
    yy=233+35*i
    txt(L,yy+3,name,9.65,'M',ink)
    a,b=float(row['standard']),float(row['strict'])
    ln(xmap(b),yy,xmap(a),yy,'#93B0B1',2)
    dot(xmap(b),yy,4,rust);dot(xmap(a),yy,4,teal)
    txt(xmap(b)-7,yy+3,s(b),9,'N',rust,'right')
    txt(xmap(a)+7,yy+3,s(a),9,'N',teal)
    txt(547,yy+3,pct(row['retained_fraction'],1),10.1,'N',ink,'right')
dot(47,351,3.2,teal);txt(55,354,'Standard spatial adjustment',9.2,'M',teal)
dot(238,351,3.2,rust);txt(246,354,'Stricter spatial adjustment',9.2,'M',rust)
para(377,'Both fits removed a plane in each slice, motion and physiological terms, and a deeper competing field. The stricter fit also removed quadratic spatial variation and three patterns learned in each slice during calibration. Energy kept is the remaining squared size of the adjusted EEG prediction.',stop=425)
box(435,83,'WHAT THE SIGN CHANGE TELLS US',
    'On the original slope scale, the removed component contributed +18.55 and the retained component contributed -2.76, giving +15.79 overall. Refitting on the retained component alone gave -3.14. The removed alignment might reflect artifacts, a true field or both.',True)
heading(549,'How much did prediction improve on held-out time blocks?')
rows=[]
for key,label in [('cv_ppm','Fit on the other time blocks'),('plus06_ppm','Fix at +0.60'),('minus06_ppm','Fix at -0.60'),('other_ppm','Transfer from the other sleeper')]:
    u=get('held_predictions',model='Z',metric=key)
    rows.append([label]+[s(float(u[field])) for field in ('S1a','S1b','S2','mean')])
table(566,['Coefficient for the distributed field','Sleeper 1 · a','Sleeper 1 · b','Sleeper 2','Mean'],rows,[52,319,389,477,559],22.4)
foot(697,'Positive values mean lower squared error in parts per million. The first two columns of numbers belong to one sleeper. The mean gives each person equal weight. A 1 ppm reduction equals 0.0001% of baseline squared error.',716)
para(739,'A known +0.60 addition changed the stricter fitted slopes by +0.595 to +0.599. Subtracting two fits on the same background cancels noise. This check cannot establish that a natural signal of that size would be detectable.',sz=9.8,lead=13.4,stop=770)
end()

start(3,'03    /    FIELD DIRECTION')
title(82,'Does the expected direction stand out?',23.0)
para(110,'MRI phase should respond mainly to the field along the scanner axis. The original study reported a much larger slope along that axis than across it [1]. We found no consistent advantage in these two sleepers.',sz=11.7,lead=16,font='M',color=ink,stop=151)
heading(176,'How much did each direction add to the fit?')
para(197,'We fitted all three directions together, then removed each in turn. Each bar shows the resulting increase in squared error in parts per million of the baseline error. The two people have equal weight. These are fits to the same data, so noise can also lengthen a bar.',sz=10.6,lead=14.4,stop=231)
mini(256,'DIRECTION')
mini(256,'STANDARD ADJUSTMENT',197)
mini(256,'STRICTER ADJUSTMENT',396)
dirs=[get('direction_comparison',task='sleep',person='both',outcome='phase',level=lv) for lv in ('adjusted','strict')]
for j,v in enumerate(dirs):
    ox=197+199*j
    for p in (0,4,8,12):
        xx=ox+p*10.1
        ln(xx,265,xx,362,gray if p==0 else faint,.55)
        txt(xx,375,str(p),8.6,'N',gray,'center')
    for i,(axis,legend) in enumerate([('Z','Z    Scanner axis'),('X','X    Transverse'),('Y','Y    Transverse')]):
        f=float(v[axis+'_ppm'])
        yy=282+i*31
        color=teal if not i else '#647C89'
        if j==0:txt(L,yy+3.3,legend,10.4,'M',teal if not i else ink)
        rect(ox,yy-5.5,f*10.1,11,color)
        txt(ox+f*10.1+6,yy+3.2,f'{f:.2f}',9.2,'N',ink)
para(400,'With standard adjustment, X explained more than Z in each person, but the X slopes had opposite signs across people. The Z slopes agreed in sign. Stricter adjustment left Z behind at least one control direction in every window.',sz=10.55,lead=14.2,stop=433)
heading(465,'Could one sleeper’s slope predict the other?')
para(485,'We transferred only the Z slope, refitting the other directions and nuisance terms in the target. Positive numbers mean less error. The extra controls and fitting procedure differ from page 2.',sz=10.3,lead=14,stop=510)
tr=[]
for lv,lab in [('adjusted','Standard'),('strict','Stricter')]:
    for method,kind in [('other','Other sleeper'),('plus06','Fixed +0.60')]:
        r=get('direction_transfer',level=lv,axis='Z',outcome='phase',method=method)
        tr.append([lab+'   /   '+kind]+[s(float(r[k]),3) for k in ('S1','S2','mean')])
table(519,['Adjustment and Z slope','Sleeper 1','Sleeper 2','Mean (ppm)'],tr,[52,355,452,559],20.5)
foot(640,'Transferring the slope helped one person and hurt the other under each adjustment. A fixed +0.60 helped all three windows under standard adjustment and hurt all three under the stricter one. The comparison is retrospective.',661)
box(676,82,'CAN THE CALCULATION DISTINGUISH DIRECTIONS?',
    'Adding +0.60 along Z shifted its fitted slope by +0.595 to +0.599. Changes along X and Y stayed below 0.0005 in absolute size. The software separated this known addition, but we still lack an independent calibration of the scanner sign, head orientation and precise timing.',True)
end()

start(4,'04    /    RETROSPECTIVE CHECKS')
title(82,'Does the timing peak survive the controls?',22.6)
def extra(name):
    with (root/'review'/(name+'.csv')).open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))
levels=('plane','quadratic_pc3')
lagdata=extra('timing_sensitivity')
series=[[r for r in lagdata if r['adjustment']==k and r['ms']!='cycle'] for k in levels]
assert all(len(v)==17 for v in series)
assert [r['ms'] for r in series[0]]==[r['ms'] for r in series[1]]
for rows,rank in zip(series,[1,10]):
    true=next(float(v['mean']) for v in rows if v['ms']=='0')
    assert 1+sum(abs(float(v['mean']))>abs(true) for v in rows)==rank
para(109,'In the 56-channel model, zero delay ranked first of 17 by absolute slope with standard adjustment. It ranked tenth with stricter adjustment. The comparison uses the same three windows as the earlier tests.',sz=11.65,lead=16.0,font='M',color=ink,stop=150)
mini(176,'SIGNED SLOPE    /    EQUAL WEIGHT PER SLEEPER')
for x0,col,label in [(355,teal,'Standard'),(455,rust,'Stricter')]:
    rect(x0,169,8,8,col)
    txt(x0+13,176,label,9.05,'M',ink)
bx=85
dx=28.96
h0=270
unit=3.65
rect(bx+8*dx-13,190,26,164,'#E5EBEB')
for val in [-20,-10,0,10,20]:
    yy=h0-val*unit
    ln(67,yy,563,yy,gray if not val else faint,.75 if not val else .55)
    txt(59,yy+3,str(val),8.7,'N',gray,'right')
for i,(old,new) in enumerate(zip(*series)):
    x=bx+i*dx
    for xx,k,col in [(x-4.4,old,teal),(x+4.4,new,rust)]:
        v=float(k['mean'])
        rect(xx-3.4,min(h0,h0-v*unit),6.8,abs(v)*unit,col)
    txt(x,365,old['ms'],8.1,'N',ink if i==8 else gray,'center')
txt(314,383,'EEG offset from slice timing (ms)    /    offsets spaced equally on the page',8.7,'M',gray,'center')
para(407,'The standard slope at zero delay was +15.794. At +4 ms it was +15.790. No single window peaked at exactly zero. The stricter fit had its largest absolute slope at +250 ms. These exploratory comparisons cannot establish a physiological delay.',sz=10.1,lead=14,stop=442)
heading(474,'Which spatial adjustment changed the result?')
steps=extra('spatial_steps')
tabrows=[]
for key,label in [('plane','Standard plane'),('quadratic','Add curvature'),('quadratic_pc3','Add three calibration patterns')]:
    v=[r for r in steps if r['adjustment']==key]
    z=[float(r['nominal']) for r in v]
    tabrows.append([label]+[s(q) for q in z]+[s(mean(z))])
table(490,['Terms removed per slice','Sleeper 1 · a','Sleeper 1 · b','Sleeper 2','Mean'],tabrows,[52,318,390,475,559],21.5)
para(599,'Curvature terms reduced the mean slope to +3.67. Calibration patterns brought it to -3.14. Allowing for the slice tilt recorded in the image headers also gave a reversal, from +14.46 to -3.89. The header alone cannot establish the physical field direction.',sz=10.25,lead=14.1,stop=638)
box(653,103,'WHY A WEAK EFFECT IS STILL POSSIBLE',
    'Inserting a field that matched our model changed the fitted slope by about +0.60. The same background appeared in both fits and canceled by subtraction. With the EEG shifted in time, slopes varied far more, with standard deviations of 7.15 and 5.06. A natural signal has no paired recording with just that signal removed.',True)
end()

start(5,'05    /    INTERPRETATION')
title(82,'How unusual was the timing result?',24.0)
para(109,'With standard adjustment, the 56-channel result looked unusual among shifted comparisons. That advantage weakened when we considered all six candidate patterns. With stricter adjustment, 52.21% of shifts matched or exceeded the absolute slope.',sz=11.3,lead=15.7,font='M',color=ink,stop=149)
heading(177,'Two retrospective checks on the same three windows')
z=get('timing',metric='slope',model='Z')
for y,h,t,b in [
   (202,pct(z['absolute_fraction']),'Distributed model alone','Of 4,410,944 combinations of shifted EEG, 119,964 matched or exceeded the observed absolute slope.'),
   (263,pct(z['six_max_fraction']),'Best of six candidate patterns','The fraction reaching that strength when each shifted comparison can use the strongest of six patterns, scaled by its own shift variability.')]:
    txt(L,y+19,h,20,'G',teal)
    txt(146,y,t,10.7,'B',ink)
    para(y+16,b,146,419,10.25,13.7,stop=y+46)
ln(L,314,E,314)
para(333,'We compared a frontal prediction, three field directions and two currents with identical modeled EEG. Within a window, all patterns used the same shift. These fractions describe two sleepers. They cannot give a population p value or account for every analysis tried.',sz=10.4,lead=14.5,stop=376)
heading(405,'What a more decisive test would need')
steps=[
('1','Match the original measurement.','Compare signed prediction maps, scan lists, timing, reconstruction sign and artifact controls with the original team. Test both spatial adjustments on identical inputs.'),
('2','Calibrate the direction and size.','Use a blinded scanner phantom with known positive, negative and zero currents. Include matched leads, motion and fluid controls. Establish the smallest recoverable field independently.'),
('3','Test new people once.','Lock one model, delay and effect size. Require prediction beyond movement, physiology, the matched swap and competing currents. Test the field direction and vary the echo time and motion encoding.')]
for i,(n,label,body) in enumerate(steps):
    yy=430+i*55
    dot(53,yy+5,9,teal);txt(53,yy+8,n,9.5,'B',white,'center')
    txt(72,yy+2,label,10.6,'B',ink)
    para(yy+16,body,72,497,9.7,13.1,stop=yy+43)
box(595,64,'CONCLUSION','We could not identify a neuronal cause or rule out a weak effect. The project code can rebuild the analysis from the public recordings and published derivatives. Other sleepers’ phase remains blind.')
mini(678,'DATA AND READING    /    CLICK TO OPEN')
link(L,695,'[1] Anthropic, Claude Conjectures #233. Original analysis and revised caveats.',
     'https://conjectures.claude.com/genome-gazing/233',9.1)
link(417,695,'Project code and data instructions','https://github.com/Adrianolima01/sleep-phase-233/tree/v0.2.0',9.1,153)
link(L,711,'[2] Picchioni, Duyn and de Zwart. OpenNeuro ds005127 v2.0.3. Selected windows and derived measures.',
     'https://doi.org/10.18112/openneuro.ds005127.v2.0.3',9.1,451)
link(514,711,'CC BY 4.0','https://creativecommons.org/licenses/by/4.0/',9.1)
link(L,727,'[3] Acquisition methods','https://doi.org/10.1016/j.jneumeth.2018.09.019',9.1)
link(168,727,'[4] Source ambiguity','https://sciscape.io/p/ce9cbd68fe148011c068a8eaca94ae8f94faab6f31a63745299647011ff2949e',9.1)
link(278,727,'[5] Alternative frontal test','https://sciscape.io/p/e125ad8bc8cfafd0b02735ff341752452c04827e5fdb8ca6bdc5205414563c58',9.1)
link(417,727,'[6] Detection limits','https://sciscape.io/p/ff0b662b2bac010117d93574629d883ea189fef96135bf5bb2d0be7cf4bd5401',9.1)
foot(748,'Items 4 to 6 are working reports. We fixed the initial windows, plan and code locally. The follow-up timing tests came later. OpenAI Codex assisted with implementation, analysis, verification and drafting.',766)
end()
c.save()
