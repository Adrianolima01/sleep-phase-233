"""Generate the static README plot from measured/spatial.csv with the standard library."""
from pathlib import Path
from xml.sax.saxutils import escape
import csv
import sys

ROOT = Path(__file__).resolve().parent
INK, TEXT = '#1E2021', '#494C4C'
BLUE, SLATE = '#2A78D6', '#778FA5'
SPINE, GUIDE = '#929494', '#E5E7E7'


def paired(rows, height, text, line, point):
    """Shared layout for the README and report, in a 468-point-wide frame."""
    if [r['window'] for r in rows] != ['S1a', 'S1b', 'S2']:
        raise ValueError('Unexpected sleep windows')

    def location(value):
        return 85 + 215 * (value + 7.5) / 53

    top, bottom = 18, height - 26
    ys = [top + (bottom - top) * (2.89 - p) / 3.4 for p in (2.38, 1.41, 0)]
    text(45, 8, 'Recording window', 8.3)
    text(13, (ys[0] + ys[1]) / 2, 'Sleeper 1', 8.2, 'left')
    text(13, ys[2], 'Sleeper 2', 8.2, 'left')
    line(53.6, ys[0], 53.6, ys[1], SPINE, .6)
    for y in ys[:2]:
        line(53.6, y, 56.85, y, SPINE, .6)
    point(311, 8, True, False)
    point(361, 8, False, False)
    text(317, 8, 'Standard', 8.3, 'left')
    text(367, 8, 'Stricter', 8.3, 'left')
    text(461, 8, 'Energy kept', 8.3, 'right')

    for tick in (-5, 0, 10, 20, 30, 40):
        x = location(tick)
        line(x, top, x, bottom, GUIDE, .37)
        if tick == 0:
            line(x, top, x, bottom, '#747777', .67, (.74, 1.21))
        line(x, bottom, x, bottom + 2, TEXT, .55)
        text(x, bottom + 7.6, str(tick).replace('-', '−'), 7.8, 'center', TEXT)
    line(85, bottom, 300, bottom, SPINE, .6)
    text(192.5, height - 8.15, 'Fitted phase slope', 9.2)

    for row, y in zip(rows, ys):
        a, b = float(row['standard']), float(row['strict'])
        xa, xb = location(a), location(b)
        line(xb, y, xa, y, '#92999D', .86)
        point(xa, y, True, True)
        point(xb, y, False, True)
        text(68, y, row['window'], 8.35, 'center', TEXT)
        text(350, y, f'{a:+.2f}'.replace('-', '−'), 8.4, 'right')
        text(395, y, f'{b:+.2f}'.replace('-', '−'), 8.4, 'right')
        text(461, y, f'{float(row["retained_fraction"]):.1%}', 8.4, 'right')


def render():
    with (ROOT / 'measured' / 'spatial.csv').open(encoding='utf8', newline='') as f:
        rows = [row for row in csv.DictReader(f) if row['task'] == 'sleep' and row['model'] == 'Z']
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1056" height="390" viewBox="0 0 468 173" role="img" aria-labelledby="title desc">',
        '<title id="title">The slope changes sign under stricter spatial adjustment</title>',
        '<desc id="desc">The 56-channel model has positive slopes in all three windows with standard adjustment and negative slopes with stricter adjustment. The first two windows are from the same person. Energy kept is the fraction of the adjusted predictor’s squared size remaining after the extra spatial controls.</desc>',
        '<rect width="468" height="173" fill="#FFFFFF"/>',
        '<g font-family="Arial, Liberation Sans, DejaVu Sans, sans-serif">',
    ]

    def text(x, y, label, size, align='center', color=INK):
        anchor = {'center': 'middle', 'left': 'start', 'right': 'end'}[align]
        svg.append(f'<text x="{x:.2f}" y="{y + size * .258:.2f}" font-size="{size}" text-anchor="{anchor}" fill="{color}">{escape(label)}</text>')

    def line(x, y, xx, yy, color, width, dash=()):
        pattern = f' stroke-dasharray="{dash[0]} {dash[1]}"' if dash else ''
        svg.append(f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{xx:.2f}" y2="{yy:.2f}" stroke="{color}" stroke-width="{width}"{pattern}/>')

    def point(x, y, std, rim):
        edge = ' stroke="#FFFFFF" stroke-width=".42"' if rim else ''
        if std:
            svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{2.5 if rim else 2.25}" fill="{BLUE}"{edge}/>')
        else:
            size = 4.55 if rim else 4.5
            svg.append(f'<rect x="{x-size/2:.2f}" y="{y-size/2:.2f}" width="{size}" height="{size}" fill="{SLATE}"{edge}/>')

    text(234, 10, 'Spatial adjustment in the 56-channel model', 11.1)
    svg.append('<g transform="translate(0 22)">')
    paired(rows, 151, text, line, point)
    svg.append('</g>')
    svg.extend(['</g>', '</svg>'])
    return '\n'.join(svg) + '\n'


if __name__ == '__main__':
    if len(sys.argv) != 2 or Path(sys.argv[1]).suffix != '.svg':
        raise SystemExit('Usage: python -B figure.py NEW_FIGURE.svg')
    with Path(sys.argv[1]).open('x', encoding='utf8', newline='\n') as fp:
        fp.write(render())
