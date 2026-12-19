"""Generate the static README plot from measured/spatial.csv with the standard library."""
from pathlib import Path
from xml.sax.saxutils import escape
import csv
import sys

ROOT = Path(__file__).resolve().parent
INK, TEXT, TEAL, RUST = '#122e39', '#425c65', '#006b61', '#a33b1c'


def render():
    with (ROOT / 'measured' / 'spatial.csv').open(encoding='utf8', newline='') as f:
        rows = [row for row in csv.DictReader(f) if row['task'] == 'sleep' and row['model'] == 'Z']
    if [r['window'] for r in rows] != ['S1a', 'S1b', 'S2']:
        raise ValueError('Unexpected sleep windows')
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1056" height="419" viewBox="0 0 1056 419" role="img" aria-labelledby="title desc">',
        '<title id="title">The slope changes sign under stricter spatial adjustment</title>',
        '<desc id="desc">The 56-channel model has positive slopes in all three windows with standard adjustment and negative slopes with stricter adjustment. The first two windows are from the same person.</desc>',
        '<rect width="1056" height="419" rx="14" fill="#f7faf9"/>',
        '<g font-family="Segoe UI, Arial, sans-serif">',
    ]

    def text(x, y, label, size=18, color=INK, weight=400, anchor='start'):
        svg.append(f'<text x="{x:.2f}" y="{y}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" fill="{color}">{escape(label)}</text>')

    def line(x, y, xx, yy, color, width=1):
        svg.append(f'<line x1="{x:.2f}" y1="{y}" x2="{xx:.2f}" y2="{yy}" stroke="{color}" stroke-width="{width}"/>')

    def point(x, y, std):
        if std:
            svg.append(f'<circle cx="{x:.2f}" cy="{y}" r="7" fill="{TEAL}"/>')
        else:
            svg.append(f'<rect x="{x-6:.2f}" y="{y-6}" width="12" height="12" fill="{RUST}"/>')

    def location(value):
        return 343 + 11.45 * value

    text(32, 43, 'The 56-channel slope changed sign in every window', 27, INK, 700)
    point(40, 81, True)
    text(58, 87, 'Standard adjustment', 18, TEAL, 600)
    point(283, 81, False)
    text(301, 87, 'Stricter adjustment', 18, RUST, 600)
    text(1024, 87, 'Secondary analysis  /  2 sleepers', 16, TEXT, 400, 'end')
    line(32, 109, 1024, 109, '#cbd9db')
    text(32, 143, 'WINDOW', 14, TEXT, 700)
    text(1020, 143, 'RETAINED¹', 14, TEXT, 700, 'end')
    for tick in (0, 10, 20, 30, 40):
        x = location(tick)
        line(x, 156, x, 328, '#81979c' if tick == 0 else '#d4e1e1', 2 if tick == 0 else 1)
        text(x, 143, str(tick), 16, TEXT, 600, 'middle')
    for i, (row, label) in enumerate(zip(rows, ['Sleeper 1, first', 'Sleeper 1, second', 'Sleeper 2'])):
        y = 184 + 58 * i
        text(32, y+6, label, 18, INK, 600)
        a, b = float(row['standard']), float(row['strict'])
        xa, xb = location(a), location(b)
        line(xb, y, xa, y, '#91abae', 3)
        point(xa, y, True)
        point(xb, y, False)
        text(xa+14, y+6, f'{a:+.2f}', 18, TEAL, 700)
        text(xb-14, y+6, f'{b:+.2f}'.replace('-', '−'), 18, RUST, 700, 'end')
        text(1020, y+6, f'{float(row["retained_fraction"]):.1%}', 18, INK, 600, 'end')
    line(32, 343, 1024, 343, '#cbd9db')
    text(32, 372, 'Each line joins two fits to the same window. The horizontal scale gives the fitted phase slope.', 17, TEXT)
    text(32, 398, '¹ Fraction of the adjusted predictor’s squared size remaining after the extra spatial controls.', 16, TEXT)
    svg.extend(['</g>', '</svg>'])
    return '\n'.join(svg) + '\n'


if __name__ == '__main__':
    if len(sys.argv) != 2 or Path(sys.argv[1]).suffix != '.svg':
        raise SystemExit('Usage: python -B figure.py NEW_FIGURE.svg')
    with Path(sys.argv[1]).open('x', encoding='utf8', newline='\n') as fp:
        fp.write(render())
