"""Generate or check the vector figure from formulas and the triangle table."""
from csv import DictReader
from pathlib import Path
from math import acosh, cosh, sqrt, tanh
import sys

BASE = Path(__file__).parent
teal, red, navy, gray, grid = '#006e71','#b4472c','#152b40','#405669','#dae1e7'


def triangle_formula(A):
    if A <= 6*acosh(2):
        return 1/9
    u = tanh(A/4)**2
    z = (0.5+sqrt(0.25+6*(1-u)))/4
    E = 1/256-1/4+2.25*z*z
    F = (z-0.25)**2*(3*z*z+z/2+1/16)
    return 7/64+(F-(1-u)*E)/(2.25*u)


def render():
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="450" viewBox="0 0 1160 450">',
             '<title>Lower endpoints by size and exact optimum for the triangle</title>',
             '<desc>The sign changes at seven states. At affinity 7.902 the three-state minimum starts to decrease from one ninth toward seven sixty-fourths.</desc>',
             '<rect width="1160" height="450" fill="white"/>',
             '<g font-family="Arial, Helvetica, sans-serif" font-size="16" fill="'+navy+'">']
    def label(x,y,s,color=navy,anchor='middle',size=16,weight=400):
        parts.append(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" font-size="{size}" font-weight="{weight}" fill="{color}">{s}</text>')
    def line(x,y,X,Y,col=grid,dash='',width=1):
        d = f' stroke-dasharray="{dash}"' if dash else ''
        parts.append(f'<path d="M{x:.2f} {y:.2f} L{X:.2f} {Y:.2f}" stroke="{col}" stroke-width="{width}"{d}/>')
    def curve(points,col):
        d = ' '.join(f'{x:.2f},{y:.2f}' for x,y in points)
        parts.append(f'<polyline points="{d}" fill="none" stroke="{col}" stroke-width="3" stroke-linejoin="round"/>')
    def dot(x,y,col,open_dot=False):
        fill = 'white' if open_dot else col
        parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.1" fill="{fill}" stroke="{col}" stroke-width="2"/>')
    label(32,39,'A    Lower endpoint by ring size',anchor='start',size=21,weight=700)
    label(608,39,'B    Minimum at fixed affinity, N = 3',anchor='start',size=21,weight=700)
    left = lambda n: 92+440*(n-3)/17
    low = lambda s: 357-273*(s+0.07)/0.19
    right = lambda A: 692+440*A/24
    high = lambda s: 357-273*(s-0.10925)/0.002
    for x1,x2,fmt,axis,ticks in [(92,532,'.2f',low,(-.06,-.03,0,.03,.06,.09,.12)),
                                  (692,1132,'.4f',high,(.1095,.1100,.1105,.1110))]:
        for q in ticks:
            y = axis(q)
            label(x1-12,y+5,format(q,fmt).replace('-','−'),gray,'end',15)
            line(x1,y,x2,y,gray if q==0 else grid)
        line(x1,84,x1,357,gray)
        line(x1,357,x2,357,gray)
    for n in [3,5,7,10,13,16,20]:
        line(left(n),357,left(n),363,gray)
        label(left(n),383,str(n),gray)
    for a in range(0,25,4):
        line(right(a),357,right(a),363,gray)
        label(right(a),383,str(a),gray)
    label(312,421,'Number of states  N',size=17)
    label(912,421,'Cycle affinity  A',size=17)
    f = lambda n: (8*n-8-n*n)/(16*(n-1)**2)
    curve([(left(n),low(f(n))) for n in range(3,21)],teal)
    for n in range(3,21):
        dot(left(n),low(f(n)),red if n==7 else teal)
    x,y = left(7),low(f(7))
    line(x+5,y-6,x+37,y-42,red,width=1.5)
    label(x+41,y-42,'N = 7',red,'start',16,700)
    label(x+41,y-21,'−1 / 576',red,'start')
    line(92,low(-1/16),532,low(-1/16),gray,'5 5')
    label(124,low(-1/16)-9,'−1 / 16',gray,'start',15)
    crit = right(6*acosh(2))
    line(crit,84,crit,357,red,'6 5',1.6)
    label(crit-12,160,'7.902',red,'end',16,700)
    line(692,high(7/64),1132,high(7/64),gray,'5 5')
    label(719,high(7/64)-9,'7 / 64',gray,'start',15)
    label(720,high(1/9)+26,'1 / 9',teal,'start',15)
    curve([(right(i/20),high(triangle_formula(i/20))) for i in range(481)],teal)
    with (BASE/'data'/'triangle.csv').open(encoding='ascii') as src:
        for j,row in enumerate(DictReader(src),1):
            a,s = float(row['affinity']),float(row['S_direct'])
            if abs(s-triangle_formula(a))>1e-13:
                raise ArithmeticError('figure data mismatch')
            if j % 6 == 3:
                dot(right(a),high(s),teal,True)
    return '\n'.join(parts+['</g>','</svg>',''])


if __name__ == '__main__':
    svg = render()
    if len(sys.argv)==2:
        with Path(sys.argv[1]).open('x',encoding='utf-8',newline='') as dst:
            dst.write(svg)
    elif (BASE/'figures.svg').read_text(encoding='utf-8') != svg:
        raise SystemExit("Figure differs from regeneration.")
    else:
        print("SVG agrees with regeneration. All 96 triangle values match.")
