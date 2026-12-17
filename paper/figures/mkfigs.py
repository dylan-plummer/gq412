"""Write the two TikZ figures of the note (standard library only):

    python3 paper/figures/mkfigs.py

fig_local.tikz  the neighborhood N = 13K4 of x, the word of an exterior vertex z, and one cell C_y.
fig_star.tikz   the local step of the proof of Theorem 1.1: (a) an allowed zero-sum star on AG(2,3),
                (b) the excluded case, a Pasch configuration of four supports.

The signed triples drawn in fig_star are checked here: each star sums to zero, every w_k has inner product -1
with z, and in (a) every support is a line of AG(2,3).
"""
from pathlib import Path

HERE = Path(__file__).resolve().parent
COL = {'z': 'pZ', 1: 'pA', 2: 'pB', 3: 'pC'}
DASH = {'z': 'solid', 1: 'dashed', 2: 'dotted', 3: 'dashdotted'}


def colors():
    # Okabe-Ito
    return ('\\definecolor{pZ}{HTML}{0072B2}\\definecolor{pA}{HTML}{D55E00}'
            '\\definecolor{pB}{HTML}{009E73}\\definecolor{pC}{HTML}{CC79A7}\n')


def dot(u, v):
    return sum(u.get(k, 0) * v.get(k, 0) for k in set(u) | set(v))


def check_star(z, ws):
    for w in ws:
        assert dot(z, w) == -1, (z, w)
        assert len(w) == 3 and all(abs(x) == 1 for x in w.values())
    keys = set(z).union(*ws)
    assert all(z.get(k, 0) + sum(w.get(k, 0) for w in ws) == 0 for k in keys)


# ---- Figure 1: local structure ---------------------------------------------------------------------------
def fig_local():
    L = [colors(), '\\begin{tikzpicture}[x=1cm,y=1cm,font=\\small]\n']
    gap = 0.95
    xs = [i * gap for i in range(13)]
    mid = xs[6]
    yN = 2.0
    word = [0, 2, 1, 3, 0, 1, 2, 3, 3, 0, 2, 1, 0]        # letter of z in each K4 (illustrative)
    # x and its edges to the blocks
    L.append(f'\\node[circle,fill=black,inner sep=1.6pt,label=above:{{$x$}}] (x) at ({mid},{yN + 1.55}) {{}};\n')
    for i, cx in enumerate(xs):
        L.append(f'\\draw[gray!60] (x) -- ({cx},{yN + 0.42});\n')
    # blocks K4 (4 dots in a 2x2 square, edges of K4)
    for i, cx in enumerate(xs):
        pts = [(cx - 0.17, yN + 0.17), (cx + 0.17, yN + 0.17), (cx - 0.17, yN - 0.17), (cx + 0.17, yN - 0.17)]
        for a in range(4):
            for b in range(a + 1, 4):
                L.append(f'\\draw[gray!70] {pts[a]} -- {pts[b]};\n')
        for a, p in enumerate(pts):
            L.append(f'\\coordinate (n{i}{a}) at {p};\n')
            L.append(f'\\fill[gray!70] {p} circle (1.3pt);\n')
        L.append(f'\\draw[rounded corners=2pt,gray] ({cx - 0.36},{yN - 0.36}) rectangle ({cx + 0.36},{yN + 0.36});\n')
        L.append(f'\\node[gray!80!black,font=\\scriptsize] at ({cx},{yN + 0.55}) {{{i + 1}}};\n')
    L.append(f'\\node[anchor=west] at ({xs[-1] + 0.5},{yN}) {{$N=13K_4$}};\n')
    # z and its word
    zpos = (xs[3], -0.6)
    L.append(f'\\node[circle,fill=pZ,inner sep=1.8pt] (z) at {zpos} {{}};\n')
    L.append(f'\\node[pZ,anchor=east] at ({zpos[0] - 0.12},{zpos[1] + 0.12}) {{$z$}};\n')
    for i, a in enumerate(word):
        L.append(f'\\draw[pZ,thin] (z) -- (n{i}{a});\n')
        L.append(f'\\fill[pZ] (n{i}{a}) circle (1.7pt);\n')
    # y = letter of z in block 1, highlighted
    L.append(f'\\node[circle,draw=black,thick,inner sep=2.6pt] (y) at (n0{word[0]}) {{}};\n')
    L.append(f'\\node[anchor=east] at ($(y)+(-0.3,0.05)$) {{$y$}};\n')
    # the cell C_y: a box around z and its three neighbors in the cell
    bx0, bx1, by0, by1 = xs[0] - 0.5, xs[6] + 0.1, -2.35, -0.2
    L.append(f'\\draw[thick,rounded corners=10pt] ({bx0},{by0}) rectangle ({bx1},{by1});\n')
    L.append(f'\\node[anchor=south west] at ({bx0 + 0.1},{by0 + 0.05}) {{$C_y$}};\n')
    wpos = [(xs[2], -1.75), (xs[3] + 0.2, -1.9), (xs[4] + 0.5, -1.65)]
    for k, p in enumerate(wpos, 1):
        L.append(f'\\node[circle,fill=black,inner sep=1.4pt] (w{k}) at {p} {{}};\n')
        L.append(f'\\node[font=\\footnotesize,anchor=west] at ({p[0] + 0.06},{p[1] - 0.12}) {{$w_{k}$}};\n')
        L.append(f'\\draw[thick] (z) -- (w{k});\n')
    # annotation
    L.append(f'\\node[anchor=west,align=left,font=\\footnotesize] at ({xs[7] - 0.1},{-1.25}) '
             '{$z$ has one neighbor in each $K_4$ (its word).\\\\'
             '$C_y$: the $48$ neighbors of $y$ outside $\\{x\\}\\cup N$,\\\\'
             'a cubic graph; $w_1,w_2,w_3$ are the neighbors\\\\'
             'of $z$ in $C_y$. Under~\\eqref{eq:one}, $y$ is the only\\\\'
             'common neighbor of $z$ and $w_k$ in $N$.};\n')
    L.append('\\end{tikzpicture}\n')
    (HERE / 'fig_local.tikz').write_text(''.join(L))


# ---- Figure 2: the local step -----------------------------------------------------------------------------
def collinear_ag(pts):
    return all(sum(p[c] for p in pts) % 3 == 0 for c in range(2))


def draw_signs(L, coords, order, offset):
    """Write the sign of each vector at each of its points, side by side, centred at point + offset(key)."""
    for key, p in coords.items():
        entries = [(name, v[key]) for name, v in order if key in v]
        n = len(entries)
        ox, oy = offset(key)
        for i, (name, s) in enumerate(entries):
            dx = 0.3 * (i - (n - 1) / 2)
            sym = '+' if s > 0 else '-'
            L.append(f'\\node[{COL[name]},font=\\footnotesize\\bfseries] at ({p[0] + ox + dx:.3f},{p[1] + oy:.3f}) {{${sym}$}};\n')


def fig_star():
    L = [colors(), '\\begin{tikzpicture}[x=1cm,y=1cm,font=\\small]\n']
    # (a) allowed star on AG(2,3); grid point (i,j) drawn at (1.5 i, 1.5 j)
    sc = 1.5
    P = lambda i, j: (sc * i, sc * j)
    z = {(0, 0): 1, (1, 0): 1, (2, 0): 1}
    w1 = {(0, 0): -1, (1, 0): -1, (2, 0): 1}
    w2 = {(2, 0): -1, (2, 1): 1, (2, 2): 1}
    w3 = {(2, 0): -1, (2, 1): -1, (2, 2): -1}
    check_star(z, [w1, w2, w3])
    for v in (z, w1, w2, w3):
        assert collinear_ag(list(v))
    for i in range(3):
        for j in range(3):
            x, y = P(i, j)
            L.append(f'\\fill[gray!60] ({x},{y}) circle (1.6pt);\n')
    def seg(v, name, shift):
        ks = sorted(v)
        a, b = P(*ks[0]), P(*ks[-1])
        dx, dy = shift
        L.append(f'\\draw[{COL[name]},very thick,{DASH[name]}] ({a[0] - 0.25 + dx:.2f},{a[1] + dy:.2f}) -- '
                 f'({b[0] + 0.25 + dx:.2f},{b[1] + dy:.2f});\n' if a[1] == b[1] else
                 f'\\draw[{COL[name]},very thick,{DASH[name]}] ({a[0] + dx:.2f},{a[1] - 0.25 + dy:.2f}) -- '
                 f'({b[0] + dx:.2f},{b[1] + 0.25 + dy:.2f});\n')
    seg(z, 'z', (0, 0)); seg(w1, 1, (0, -0.14)); seg(w2, 2, (0, 0)); seg(w3, 3, (0.14, 0))
    coords = {k: P(*k) for k in [(i, j) for i in range(3) for j in range(3)]}
    draw_signs(L, coords, [('z', z), (1, w1), (2, w2), (3, w3)],
               lambda k: (1.05, 0.0) if k == (2, 0) else ((-0.42, 0.0) if k[0] == 2 else (0.0, 0.3)))
    L.append(f'\\node[pZ,anchor=east] at ({P(0, 0)[0] - 0.35},{P(0, 0)[1] - 0.1}) {{$S_z$}};\n')
    L.append(f'\\node[pB,anchor=west] at ({P(2, 2)[0] + 0.3},{P(2, 2)[1] - 0.6}) {{$w_2,w_3$}};\n')
    L.append(f'\\node[pA,anchor=north] at ({P(1, 0)[0]},{P(1, 0)[1] - 0.3}) {{$w_1$ on $S_z$}};\n')
    L.append(f'\\node[anchor=north,align=center] at ({P(1, 0)[0]},{-1.0}) '
             '{(a) allowed: $w_1$ has support $S_z$};\n')

    # (b) the excluded case: complete quadrilateral (Pasch), drawn in the plane
    ox = 5.6
    s1, s3, s2 = (ox + 0.0, 0.0), (ox + 6.0, 0.0), (ox + 8.0, 0.0)
    p13, p12, p23 = (ox + 3.0, 3.0), (ox + 2.0, 2.0), (ox + 5.0, 1.0)
    names = {'s1': s1, 's2': s2, 's3': s3, 'p12': p12, 'p13': p13, 'p23': p23}
    z = {'s1': 1, 's2': 1, 's3': 1}
    w1 = {'s1': -1, 'p12': 1, 'p13': 1}
    w2 = {'s2': -1, 'p12': -1, 'p23': 1}
    w3 = {'s3': -1, 'p13': -1, 'p23': -1}
    check_star(z, [w1, w2, w3])
    # each pair of the w_k meets in exactly one point; the configuration has six points, each on two triples
    trip = [set(z), set(w1), set(w2), set(w3)]
    pts = set().union(*trip)
    assert len(pts) == 6 and all(sum(p in t for t in trip) == 2 for p in pts)
    def line(a, b, name):
        (x1, y1), (x2, y2) = names[a], names[b]
        ux, uy = x2 - x1, y2 - y1
        n = (ux * ux + uy * uy) ** 0.5
        e = 0.35
        L.append(f'\\draw[{COL[name]},very thick,{DASH[name]}] ({x1 - e * ux / n:.2f},{y1 - e * uy / n:.2f}) -- '
                 f'({x2 + e * ux / n:.2f},{y2 + e * uy / n:.2f});\n')
    line('s1', 's2', 'z'); line('s1', 'p13', 1); line('s2', 'p12', 2); line('s3', 'p13', 3)
    for k, p in names.items():
        L.append(f'\\fill[black] ({p[0]},{p[1]}) circle (1.6pt);\n')
    OFF = {'s1': (0.45, -0.32), 's2': (-0.45, -0.32), 's3': (-0.45, -0.32),
           'p12': (0.0, -0.42), 'p13': (0.0, 0.45), 'p23': (0.3, 0.38)}
    draw_signs(L, names, [('z', z), (1, w1), (2, w2), (3, w3)], OFF.get)
    L.append(f'\\node[pZ,anchor=west] at ({s2[0] + 0.4},{s2[1] - 0.05}) {{$S_z$}};\n')
    L.append(f'\\node[pA,anchor=east] at ({ox + 0.85},{1.35}) {{$w_1$}};\n')
    L.append(f'\\node[pB,anchor=north] at ({ox + 3.4},{1.45}) {{$w_2$}};\n')
    L.append(f'\\node[pC,anchor=west] at ({ox + 4.35},{2.15}) {{$w_3$}};\n')
    L.append(f'\\node[anchor=north,align=center] at ({ox + 4.0},{-1.0}) '
             '{(b) excluded: no $w_k$ on $S_z$ gives four supports on six points,\\\\'
             'each point on two (a Pasch configuration; Lemma~\\ref{lem:pasch})};\n')
    L.append('\\end{tikzpicture}\n')
    (HERE / 'fig_star.tikz').write_text(''.join(L))


if __name__ == '__main__':
    fig_local()
    fig_star()
    print('wrote fig_local.tikz, fig_star.tikz')
