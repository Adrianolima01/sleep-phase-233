"""Render a five-page review draft. Arial or Liberation Sans and ReportLab 4.4.9."""
from pathlib import Path
import csv,sys,json
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.utils import simpleSplit
import figure
root=Path(__file__).resolve().parent
dest=Path(sys.argv[1]).resolve()
if dest.exists() or dest.suffix.lower()!='.pdf':raise ValueError('Use a fresh target PDF')
dest.parent.mkdir(parents=True,exist_ok=True)
# Use the same font family for plots and prose. Prefer the manuscript face.
for directory, regular, bold in [
    ('C:/Windows/Fonts', 'arial.ttf', 'arialbd.ttf'),
    ('/System/Library/Fonts/Supplemental', 'Arial.ttf', 'Arial Bold.ttf'),
    ('/usr/share/fonts/truetype/liberation2', 'LiberationSans-Regular.ttf', 'LiberationSans-Bold.ttf'),
    ('/usr/share/fonts/truetype/liberation', 'LiberationSans-Regular.ttf', 'LiberationSans-Bold.ttf')
]:
    if all((Path(directory)/face).is_file() for face in (regular, bold)):
        pdfmetrics.registerFont(TTFont('R', str(Path(directory)/regular)))
        pdfmetrics.registerFont(TTFont('B', str(Path(directory)/bold)))
        break
else:
    raise RuntimeError('Install Arial or Liberation Sans to render the report.')
W,H=612,820
L,E=42,570
ink, muted, gray = figure.INK, '#34393D', '#535B60'
faint, white, blue_ink = '#DEE2E5', '#FFFFFF', '#205DA8'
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
def txt(x, y, val, sz=10, font='R', color=ink, align='left', limit=None, tracking=0):
    val = str(val)
    width = pdfmetrics.stringWidth(val, font, sz) + (len(val)-1)*tracking
    left = x - width*{'left':0, 'center':.5, 'right':1}[align]
    if left < 14 or left+width > W-14 or (limit and width > limit+.1):
        raise ValueError(f'Page {page}, width {width:.1f} at {y}: {val}')
    c.setFillColor(HexColor(color))
    line = c.beginText(left, H-y)
    line.setFont(font, sz)
    line.setCharSpace(tracking)
    line.textOut(val)
    line.setCharSpace(0)
    c.drawText(line)
    return width


def para(y, val, x=L, w=528, sz=10.9, lead=15.1, font='R', color=muted, stop=999):
    lines = simpleSplit(val, font, sz, w)
    # Rebalance a short last line without taking an extra line of space.
    if len(lines)>1 and pdfmetrics.stringWidth(lines[-1], font, sz) < w*.27:
        for fraction in (.98, .96, .94, .92, .90):
            trial = simpleSplit(val, font, sz, w*fraction)
            if len(trial) > len(lines):
                break
            lines = trial
    for j, line in enumerate(lines):
        txt(x, y+j*lead, line, sz, font, color, limit=w)
    bottom = y+(len(lines)-1)*lead
    if bottom > stop+.2:
        raise ValueError(f'Page {page}, {bottom:.1f} exceeds {stop}: {val[:65]}')
    return bottom


def link(x, y, val, url, sz=9.3, limit=None):
    width = txt(x, y, val, sz, 'R', blue_ink, limit=limit)
    ln(x, y+2, x+width, y+2, '#AEC9E9', .4)
    c.linkURL(url, (x, H-y-3, x+width, H-y+sz+1), relative=0, thickness=0)


def start(i, name):
    global page
    page = i
    txt(L, 33, 'Phase 233', 10.6, 'B', blue_ink)
    txt(102, 33, 'Research response', 9.5, color=gray)
    label_width = txt(480, 33, name, 9.5, color=ink, align='right')
    txt(473-label_width, 33, f'{i:02d}', 9.5, 'B', blue_ink, 'right')
    # Five markers track the sections and link to their pages.
    c.bookmarkPage(str(i))
    c.addOutlineEntry(name, str(i))
    ln(497, 29.8, 565, 29.8, '#B9C9D9', .7)
    for j in range(1,6):
        x = 497 + 17*(j-1)
        c.setStrokeColor(HexColor(figure.SLATE))
        c.setFillColor(HexColor(figure.BLUE if j == i else white))
        c.setLineWidth(1)
        c.circle(x, H-29.8, 3.6 if j == i else 2.5, stroke=int(j != i), fill=1)
        c.linkRect('', str(j), (x-7, H-37, x+7, H-23), thickness=0)
    ln(L, 778, E, 778, '#C7CBCD', .55)
    txt(L, 797, 'Adriano Lima', 9.2, 'B')
    txt(118, 797, 'Review draft     /     19 Dec 2026', 8.8, color=gray)
    txt(518, 797, 'Claude Conjecture #233', 8.8, color=gray, align='right')
    txt(E, 797, f'{i} / 5', 9.2, color=ink, align='right')


def title(y, val, sz=26.35):
    txt(L, y, val, sz, 'R', limit=528, tracking=-.030*(sz-.55))


def heading(y, val):
    txt(L, y, val, 15.1, 'R', limit=528, tracking=-.26)


def foot(y, val, stop):
    para(y, val, sz=9.35, lead=12.9, color=gray, stop=stop)


def aside(y, h, label, body):
    # A margin question next to the answer, on the same white page as the data.
    ln(L, y, E, y, '#BCC6D0', .6)
    ln(L, y, L+27, y, figure.BLUE, 1.5)
    para(y+20, label, L, 132, 12.2, 15, 'B', blue_ink, y+h-4)
    para(y+19, body, L+149, 379, 10.35, 14, 'R', muted, y+h-3)


def table(y, head, cells, xs, step=25):
    # Tabular figures in Arial align the decimal places at the right edge.
    for j, (loc, label) in enumerate(zip(xs, head)):
        txt(loc, y+13.5, label, 9.05, 'B', ink, 'right' if j else 'left')
    ln(L, y+21, E, y+21, '#81888E', .7)
    for i, row in enumerate(cells):
        top = y+21+step*i
        if i:
            ln(L, top, E, top, '#B9C3CD' if page==3 and i==2 else '#E3E6E8', .5)
        for j, (loc, value) in enumerate(zip(xs, row)):
            baseline = top+step/2+3.4
            if page==3 and not j:
                plot_point(loc+2.5, baseline-3.4, value.startswith('Standard'), False)
                loc += 12
            txt(loc, baseline, value, 10.2, 'R', ink, 'right' if j else 'left')
    bottom = y+21+step*len(cells)
    ln(L, bottom, E, bottom, '#A6ABAE', .55)


# Draw each figure in the same 468-point frame as the standalone artwork.
def begin_plot(top, bottom):
    scale = (E - L) / 468
    c.saveState()
    c.translate(L, H - top - H * scale)
    c.scale(scale, scale)
    return (bottom - top) / scale


def plot_text(x, y, label, size, align='center', color=figure.INK, bold=False):
    c.setFont('B' if bold else 'R', size)
    c.setFillColor(HexColor(color))
    draw = {'left': c.drawString, 'center': c.drawCentredString, 'right': c.drawRightString}
    draw[align](x, H - y - size * .246, label)


def plot_point(x, y, standard, rim):
    c.setFillColor(HexColor(figure.BLUE if standard else figure.SLATE))
    c.setStrokeColor(HexColor(white))
    c.setLineWidth(.42)
    if standard:
        c.circle(x, H-y, 2.5 if rim else 2.25, fill=1, stroke=int(rim))
    else:
        size = 4.55 if rim else 4.5
        c.rect(x-size/2, H-y-size/2, size, size, fill=1, stroke=int(rim))


def offset_plot(rows, height, comparison=None):
    # The tested lags are categories. In both panels they have equal spacing.
    signed = comparison is not None
    top, bottom = (17 if signed else 5), height - 26
    left, right = 41, 460
    step = (right - left) / (len(rows) + .16)
    centers = [left + (i + .58) * step for i in range(len(rows))]
    pos = next(i for i, r in enumerate(rows) if r['ms'] == '0')
    low, high = (-20, 20) if signed else (0, 32.2)
    def y(value):
        return bottom - (value - low) * (bottom - top) / (high - low)

    if signed:
        rect(centers[pos]-.47*step, top, .94*step, bottom-top, '#F0F2F3')
        plot_text(8, 8, 'Equal weight per sleeper', 7.6, 'left', figure.TEXT)
        for x, color, label in [(155.7, figure.BLUE, 'Standard adjustment'),
                                (262.4, figure.SLATE, 'Stricter adjustment')]:
            rect(x, 3.55, 10.3, 5.8, color)
            plot_text(x+14, 6.5, label, 8.25, 'left')
    for v in ([-20, -10, 0, 10, 20] if signed else [0, 10, 20, 30]):
        ln(left, y(v), right, y(v), figure.GUIDE, .37)
        ln(left-2, y(v), left, y(v), figure.TEXT, .55)
        plot_text(left-4, y(v)+1, str(v).replace('-', '−'), 7.8, 'right', figure.TEXT)
    ln(left, bottom, right, bottom, figure.SPINE, .6)
    ln(left, top, left, bottom, figure.SPINE, .6)
    c.saveState()
    c.translate(19.45 if signed else 24.09, H-(top+bottom)/2)
    c.rotate(90)
    c.setFillColor(HexColor(figure.INK))
    c.setFont('R', 9.2)
    c.drawCentredString(0, 0, 'Signed slope' if signed else 'Absolute slope')
    c.restoreState()
    for i, (x, row) in enumerate(zip(centers, rows)):
        ln(x, bottom, x, bottom+1.85, figure.TEXT, .55)
        plot_text(x, bottom+7, row['ms'].replace('-', '−'), 7.3, 'center',
                  figure.INK if i == pos else figure.TEXT, i == pos)
    plot_text((left+right)/2, height-8.35, 'EEG offset (ms, shown at equal spacing)', 8.8)

    if signed:
        for x, old, new in zip(centers, rows, comparison):
            for dx, r, color in [(-.177, old, figure.BLUE), (.177, new, figure.SLATE)]:
                end = y(float(r['mean']))
                rect(x+(dx-.159)*step, min(end, y(0)), .318*step, abs(end-y(0)), color)
        ln(left, y(0), right, y(0), '#848A8E', .65)
    else:
        vals = [abs(float(r['mean'])) for r in rows]
        peak = vals.index(max(vals))
        for i, (x, v) in enumerate(zip(centers, vals)):
            rect(x-.27*step, y(v), .54*step, bottom-y(v), figure.BLUE if i == pos else '#ADBCC7')
            if i in (pos, peak):
                rect(x-10.7, y(v)-10.8, 21.4, 8.7, white)
                plot_text(x, y(v)-6, f'{v:.2f}', 8.1)


def end():
    c.showPage()


start(1, 'The direct test')
title(82,'Does sleep EEG predict MRI phase',29.8)
title(113,'at the same moment?',29.8)
para(140,'The frontal model failed our timing and prediction checks. A second model showed a small association, but its sign changed when we removed more spatial variation. We cannot yet tell whether neuronal currents caused it.',sz=12.0,lead=16.6,font='R',color=ink,stop=178)
heading(205,'What the conjecture predicts')
para(228,'Magnetic fields from slow waves of neuronal current may shift MRI phase as the waves occur. The slope measures how strongly phase tracks the predicted field. In 15 sleepers, #233 reports 0.59 at the same moment and 0.01 after swapping EEG across similar heartbeat and breathing cycles [1]. Our model and estimator differ, so the slopes are on different scales.',stop=286)
heading(309,'The frontal prediction failed three checks')
para(333,'We fixed three 10-minute non-REM windows from two people in the same dataset before reading their sleep phase [2]. The first 24 volumes per window set the mask and weights. We tested 525 changes over 26.25 minutes, giving each person half the weight.',stop=368)
front=get('timing',metric='slope',model='F')
cut=json.loads((root/'inputs/source_record.json').read_text())['original_decision']['shift_abs_95']
table(386,['Check','Observed','Required for the screen'],[
    ['Absolute frontal slope',f"{abs(metric('front')):.2f}",f'Above {cut:.2f} from shifted EEG'],
    ['Same moment vs matched swap',f"{abs(metric('front')):.2f}",f"Above {abs(metric('cycle')):.2f} for the swap"],
    ['Held-out squared error',f"{abs(metric('F_cv_ppm')):.2f} ppm higher",'Lower than the baseline']
    ],[42,328,570],24)
foot(498,'The signed frontal slope was -10.86. The matched swap gave -15.98. The two people agreed in sign. Training the frontal coefficient on the other person improved prediction in both. The rule required all checks to pass.',519)
heading(546,'Zero delay ranked seventh out of 15 by absolute slope')
lags=tab('lags')
offset_plot(lags, begin_plot(560, 699))
c.restoreState()
para(715,'Across 4,410,944 combinations of larger time shifts, 23.58% gave an absolute frontal slope at least this large. These comparisons describe two sleepers. They cannot establish a population effect or identify the delay of a biological process.',sz=10.4,lead=14.5,stop=760)
end()

start(2, 'The secondary result')
title(81,'The 56-channel association changes sign')
para(107,'The distributed model used 56 scalp electrodes to predict the field along the nominal scanner axis. In the standard analysis, its slope was positive in every sleep window. With a stricter spatial adjustment, it was negative in every window.',sz=11.7,lead=16.2,font='R',color=ink,stop=153)
heading(174,'Same recordings, same EEG, different spatial controls')
zrows=[r for r in tab('spatial') if r['task']=='sleep' and r['model']=='Z']
figure.paired(zrows, begin_plot(190, 362), plot_text, ln, plot_point)
c.restoreState()
para(380,'Both fits removed a plane in each slice, motion and physiological terms, and a deeper competing field. The stricter fit also removed quadratic spatial variation and three patterns learned in each slice during calibration. Energy kept is the remaining squared size of the adjusted EEG prediction.',stop=425)
aside(435,83, 'What the sign change tells us',
    'On the original slope scale, the removed component contributed +18.55 and the retained component contributed -2.76, giving +15.79 overall. Refitting on the retained component alone gave -3.14. The removed alignment might reflect artifacts, a true field or both.')
heading(549,'How much did prediction improve on held-out time blocks?')
rows=[]
for key,label in [('cv_ppm','Fit on the other time blocks'),('plus06_ppm','Fix at +0.60'),('minus06_ppm','Fix at -0.60'),('other_ppm','Transfer from the other sleeper')]:
    u=get('held_predictions',model='Z',metric=key)
    rows.append([label]+[s(float(u[field])) for field in ('S1a','S1b','S2','mean')])
table(566,['Coefficient for the distributed field','Sleeper 1 · a','Sleeper 1 · b','Sleeper 2','Mean'],rows,[42,304,392,481,570],22.4)
foot(697,'Positive values mean lower squared error in parts per million. The first two columns of numbers belong to one sleeper. The mean gives each person equal weight. A 1 ppm reduction equals 0.0001% of baseline squared error.',716)
para(735,'A known +0.60 addition changed the stricter fitted slopes by +0.595 to +0.599. Subtracting two fits on the same background cancels noise. This check cannot establish that a natural signal of that size would be detectable.',sz=9.8,lead=13.4,stop=770)
end()

start(3, 'Field direction')
title(82,'Does the expected direction stand out?')
para(110,'MRI phase should respond mainly to the field along the scanner axis. The original study reported a much larger slope along that axis than across it [1]. We found no consistent advantage in these two sleepers.',sz=11.7,lead=16,font='R',color=ink,stop=151)
heading(176,'How much did each direction add to the fit?')
para(196,'We fitted all three directions together, then removed each in turn. Each bar shows the resulting increase in squared error in parts per million of the baseline error. The two people have equal weight. These are fits to the same data, so noise can also lengthen a bar.',sz=10.6,lead=14.4,stop=230)
dirs=[get('direction_comparison',task='sleep',person='both',outcome='phase',level=lv) for lv in ('adjusted','strict')]
height = begin_plot(242, 390)
top, bottom = 15, height-25
step = (bottom-top)/3
for j, (row, color, label) in enumerate(zip(dirs, (figure.BLUE, figure.SLATE),
                                            ('Standard adjustment', 'Stricter adjustment'))):
    x0, width = 86 + 201*j, 173
    plot_text(x0+width/2, 8.7, label, 9.25)
    for q in (0, 4, 8, 12):
        x = x0 + width*q/15
        ln(x, top, x, bottom, figure.GUIDE, .37)
        ln(x, bottom, x, bottom+2, figure.TEXT, .55)
        plot_text(x, bottom+7.8, str(q), 7.8, 'center', figure.TEXT)
    ln(x0, bottom, x0+width, bottom, figure.SPINE, .6)
    for i, (axis, name) in enumerate([('Z','Z   Scanner axis'),('X','X   Transverse'),('Y','Y   Transverse')]):
        v = float(row[axis+'_ppm'])
        y = top + step*(i+.5)
        if j == 0:
            plot_text(x0-6, y+1.15, name, 8.5, 'right', figure.TEXT)
        length = width*v/15
        rect(x0, y-.19*step, length, .38*step, color)
        rect(x0+length+2.8, y-4.1, 19.7, 8.2, white)
        plot_text(x0+length+3, y, f'{v:.2f}', 8.15, 'left')
    ln(x0, top, x0, bottom, figure.SPINE, .6)
plot_text(273, height-5, 'Increase in squared error when omitted (ppm)', 9.2)
c.restoreState()
para(408,'With standard adjustment, X explained more than Z in each person, but the X slopes had opposite signs across people. The Z slopes agreed in sign. Stricter adjustment left Z behind at least one control direction in every window.',sz=10.55,lead=14.2,stop=439)
heading(470,'Could one sleeper’s slope predict the other?')
para(491,'We transferred only the Z slope, refitting the other directions and nuisance terms in the target. Positive numbers mean less error. The extra controls and fitting procedure differ from page 2.',sz=10.3,lead=14,stop=513)
tr=[]
for lv,lab in [('adjusted','Standard'),('strict','Stricter')]:
    for method,kind in [('other','Other sleeper'),('plus06','Fixed +0.60')]:
        r=get('direction_transfer',level=lv,axis='Z',outcome='phase',method=method)
        tr.append([lab+'   /   '+kind]+[s(float(r[k]),3) for k in ('S1','S2','mean')])
table(519,['Adjustment and Z slope','Sleeper 1','Sleeper 2','Mean (ppm)'],tr,[42,332,449,570],20.5)
foot(640,'Transferring the slope helped one person and hurt the other under each adjustment. A fixed +0.60 helped all three windows under standard adjustment and hurt all three under the stricter one. The comparison is retrospective.',661)
aside(676,82, 'Can the calculation distinguish directions?',
    'Adding +0.60 along Z shifted its fitted slope by +0.595 to +0.599. Changes along X and Y stayed below 0.0005 in absolute size. The software separated this known addition, but we still lack an independent calibration of the scanner sign, head orientation and precise timing.')
end()

start(4, 'Retrospective checks')
title(82,'Does the timing peak survive the controls?')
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
para(109,'In the 56-channel model, zero delay ranked first of 17 by absolute slope with standard adjustment. It ranked tenth with stricter adjustment. The comparison uses the same three windows as the earlier tests.',sz=11.65,lead=16.0,font='R',color=ink,stop=150)
offset_plot(series[0], begin_plot(157, 392), series[1])
c.restoreState()
para(410,'The standard slope at zero delay was +15.794. At +4 ms it was +15.790. No single window peaked at exactly zero. The stricter fit had its largest absolute slope at +250 ms. These exploratory comparisons cannot establish a physiological delay.',sz=10.1,lead=14,stop=442)
heading(474,'Which spatial adjustment changed the result?')
steps=extra('spatial_steps')
tabrows=[]
for key,label in [('plane','Standard plane'),('quadratic','Add curvature'),('quadratic_pc3','Add three calibration patterns')]:
    v=[r for r in steps if r['adjustment']==key]
    z=[float(r['nominal']) for r in v]
    tabrows.append([label]+[s(q) for q in z]+[s(mean(z))])
table(490,['Terms removed per slice','Sleeper 1 · a','Sleeper 1 · b','Sleeper 2','Mean'],tabrows,[42,304,392,481,570],21.5)
para(600,'Curvature terms reduced the mean slope to +3.67. Calibration patterns brought it to -3.14. Allowing for the slice tilt recorded in the image headers also gave a reversal, from +14.46 to -3.89. The header alone cannot establish the physical field direction.',sz=10.25,lead=14.1,stop=638)
aside(653,103, 'Why a weak effect is still possible',
    'Inserting a field that matched our model changed the fitted slope by about +0.60. The same background appeared in both fits and canceled by subtraction. With the EEG shifted in time, slopes varied far more, with standard deviations of 7.15 and 5.06. A natural signal has no paired recording with just that signal removed.')
end()

start(5, 'Interpretation')
title(82,'How unusual was the timing result?')
para(109,'With standard adjustment, the 56-channel result looked unusual among shifted comparisons. That advantage weakened when we considered all six candidate patterns. With stricter adjustment, 52.21% of shifts matched or exceeded the absolute slope.',sz=11.3,lead=15.7,font='R',color=ink,stop=149)
heading(177,'Two retrospective checks on the same three windows')
z=get('timing',metric='slope',model='Z')
for x,h,t,b in [
   (L,pct(z['absolute_fraction']),'Distributed model alone','Of 4,410,944 combinations of shifted EEG, 119,964 matched or exceeded the observed absolute slope.'),
   (L+275,pct(z['six_max_fraction']),'Best of six candidate patterns','The fraction reaching that strength when each shifted comparison can use the strongest of six patterns, scaled by its own shift variability.')]:
    txt(x, 217, h, 26.2, 'R', ink, tracking=-.8)
    txt(x, 239, t, 10.9, 'B', ink)
    para(256, b, x, 246, 10.35, 13.9, stop=298)
ln(L, 306, E, 306)
para(325,'We compared a frontal prediction, three field directions and two currents with identical modeled EEG. Within a window, all patterns used the same shift. These fractions describe two sleepers. They cannot give a population p value or account for every analysis tried.',sz=10.4,lead=14.5,stop=376)
heading(394,'What a more decisive test would need')
steps=[
('1','Match the original measurement.','Compare signed prediction maps, scan lists, timing, reconstruction sign and artifact controls with the original team. Test both spatial adjustments on identical inputs.'),
('2','Calibrate the direction and size.','Use a blinded scanner phantom with known positive, negative and zero currents. Include matched leads, motion and fluid controls. Establish the smallest recoverable field independently.'),
('3','Test new people once.','Lock one model, delay and effect size. Require prediction beyond movement, physiology, the matched swap and competing currents. Test the field direction and vary the echo time and motion encoding.')]
for i,(n,label,body) in enumerate(steps):
    yy = 422 + i*54
    txt(L, yy+2, n, 16, 'R', blue_ink)
    txt(67, yy, label, 10.9, 'B', ink)
    para(yy+15, body, 67, 503, 10.05, 13.25, stop=yy+42)
aside(585, 65, 'Conclusion','We could not identify a neuronal cause or rule out a weak effect. The project code can rebuild the analysis from the public recordings and published derivatives. Other sleepers’ phase remains blind.')
txt(L, 671, 'Data and reading', 11, 'B')
txt(143, 671, 'Click to open', 9, color=gray)
link(L,691,'[1] Anthropic, Claude Conjectures #233. Original analysis and revised caveats.',
     'https://conjectures.claude.com/genome-gazing/233',9.1)
link(417,691,'Project code and data instructions','https://github.com/Adrianolima01/sleep-phase-233/tree/v0.2.0',9.1,153)
link(L,708,'[2] Picchioni, Duyn and de Zwart. OpenNeuro ds005127 v2.0.3. Selected windows and derived measures.',
     'https://doi.org/10.18112/openneuro.ds005127.v2.0.3',9.1,451)
link(514,708,'CC BY 4.0','https://creativecommons.org/licenses/by/4.0/',9.1)
link(L,725,'[3] Acquisition methods','https://doi.org/10.1016/j.jneumeth.2018.09.019',9.1)
link(168,725,'[4] Source ambiguity','https://sciscape.io/p/ce9cbd68fe148011c068a8eaca94ae8f94faab6f31a63745299647011ff2949e',9.1)
link(278,725,'[5] Alternative frontal test','https://sciscape.io/p/e125ad8bc8cfafd0b02735ff341752452c04827e5fdb8ca6bdc5205414563c58',9.1)
link(417,725,'[6] Detection limits','https://sciscape.io/p/ff0b662b2bac010117d93574629d883ea189fef96135bf5bb2d0be7cf4bd5401',9.1)
foot(748,'Items 4 to 6 are working reports. We fixed the initial windows, plan and code locally. The follow-up timing tests came later. OpenAI Codex assisted with implementation, analysis, verification and drafting.',766)
end()
c.save()
