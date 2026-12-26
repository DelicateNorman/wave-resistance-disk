"""Ball checks for a sufficient finite multiband certificate. See proof.tex."""
import json
import sys
from pathlib import Path
from flint import arb as A, ctx
ctx.prec = 128
pi = A.pi()


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def decode(rows):
    require(type(rows) is list and 1 <= len(rows) <= 96, 'rows')
    last = 0
    xs, ys = [], []
    for row in rows:
        require(type(row) is list and len(row) == 2, 'pairs')
        i, n = row
        require(type(i) is type(n) is int, 'integer indices and weights')
        require(last < i <= 96 and 1 <= n <= 10**7, 'order/range')
        last = i
        L = A(n * 10001) / 10**11
        if i <= 32:
            h = pi * 32 / (64 + i)
            c = h.cos()
            xs.append((i, L / h, h, c, (1 / c).acosh()))
        else:
            s = A(i) / 32
            w = s*s*(s*s - 1)
            ys.append((i, L, w, w.sqrt()))
    return xs, ys


def growth(xs, ys):
    r = A(373) / 500
    costs = []
    for j in range(33):
        th = j * pi / 64
        x, y = 17 * th.cos(), 17 * th.sin()
        g = sum(l * (((h*x).cosh()/c).acosh()-rho)
                for i, l, h, c, rho in xs)
        g += sum(L * ((w+y*y).sqrt()-B) for i, L, w, B in ys)
        q = 17 * r * (pi/128).cos() - g
        require(q > 1, f'exponential moment {j}')
        costs.append(q)
    return min(costs, key=float)


def spectral(xs, ys):
    tail = sum(L*B for i, L, w, B in ys)
    require(tail > 1, 'high-frequency tail')
    base = sum(l*rho for i, l, h, c, rho in xs)
    vals = []
    for j in range(3200):
        lo = 1 + A(j)/1600
        hi = 1 + A(j+1)/1600
        v2 = lo*lo*(lo*lo-1)
        val = base + tail
        for i, l, h, c, rho in xs:
            if j+1 > 1600+50*i:
                val -= l*rho
            elif j+1 > 50*i:
                val -= l*(-(h*hi).cos()/c).acosh()
        for i, L, w, B in ys:
            if j < 50*(i-32):
                val -= L*(w-v2).sqrt()
        require(val > 1, f'spectral interval {j}')
        vals.append(val)
    return min(vals, key=float), tail


def strip():
    a = A(34)/25
    d = (a*a-1).sqrt()
    x = (1/a).asin()
    term = total = A(1)
    for n in range(1, 81):
        term *= ((2*n-1)/(2*n*a))**2
        total += term
    K = pi/2 * (total + term/(a*a-1))
    upper = (d+a*(2*x).sin()*K/pi)/(1-2*x/pi)
    require(upper < A(733)/200, 'strip bound')
    return upper


def reject(rows):
    try:
        x, y = decode(rows)
        spectral(x, y)
        growth(x, y)
    except ValueError as e:
        print('rejected', e)
        return
    raise RuntimeError('negative control accepted')


if __name__ == '__main__':
    p = Path(sys.argv[1]) if len(sys.argv)>1 else Path('widths.json')
    rows = json.loads(p.read_text())
    x, y = decode(rows)
    print('factors', len(x), len(y))
    print('spectral 3200 cells, tail', *spectral(x, y))
    print('moment 33 angles', growth(x, y))
    b = A(47)/25
    h = pi/(1+b)
    single = 1/((h/(1/h.cos()).acosh())**2 + 1/(b*b*(b*b-1))).sqrt()
    require(single > A(59)/50, 'single pair')
    print('single pair', single)
    print('strip', strip())
    if len(sys.argv)==1:
        reject([[True, 1]])
        reject(rows[::-1])
        reject([r for r in rows if r[0] <= 32])
        reject([r for r in rows if r[0] != 20])
        reject([[i, 2*n] for i, n in rows])
    print('ACCEPT numerical inequalities')
