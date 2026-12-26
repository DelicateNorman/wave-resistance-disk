"""Independent diagnostics. No interval claims in this file."""
import json
from collections import defaultdict
from fractions import Fraction as F
import numpy as np
import mpmath as mp
mp.mp.dps = 65
a = mp.mpf(34)/25
x = mp.asin(1/a)
def kernel(y):
    return mp.sin(2*x)/(mp.pi*(mp.cosh(2*y)+mp.cos(2*x)))
weight = 2*mp.quad(kernel,[0,1,mp.inf])
value = 2*mp.quad(lambda y: kernel(y)*mp.sqrt((a*mp.cosh(y))**2-1), [0,1,mp.inf])
bound = (value + a*a*mp.sin(2*x)/2)/(1-weight)
assert abs(weight-2*x/mp.pi)<mp.mpf('1e-52')
assert abs(bound-mp.mpf('3.664453728145516710614038569'))<mp.mpf('1e-26')
print('direct Poisson cost',mp.nstr(bound,32))

for d in [F(1),F(101,100),F(3,2),F(8)]:
    prev, cur = {0: F(1)}, {-1:d/2,1:d/2}
    for n in range(2,49):
        new = defaultdict(F)
        for i,m in cur.items():
            new[i-1] += d*m
            new[i+1] += d*m
        for i,m in prev.items():
            new[i] -= m
        assert min(new.values())>=0
        assert sum(new.values())==2*d*sum(cur.values())-sum(prev.values())
        prev, cur = cur, new
print('exact Laurent recurrence through 48 at four dilations')

# Independent frequency sweep, using the periodic envelope on every x lobe.
# A separate finite-T moment test uses log cosh instead of the asymptotic cost.
s = np.linspace(1,4,120001)
v = np.sqrt((s**2-1)*s**2)
phi = np.linspace(0,np.pi/2,8193)
T = 12000
rate, mgf = np.zeros_like(s),np.zeros_like(phi)
logcosh = lambda x: np.logaddexp(x,-x)-np.log(2)
for i,n in json.load(open('widths.json')):
    L = n*1.0001e-7
    if i<=32:
        h = np.pi/(2+i/32)
        alpha = np.arcsinh(np.tan(h))
        ratio = np.cos(s*h)/np.cos(h)
        rate += L/h*(alpha-np.arccosh(np.maximum(1,np.abs(ratio))))
        degree = np.floor(T*L/h)
        z = np.cosh(h*17*np.cos(phi))/np.cos(h)
        mgf += logcosh(degree*np.arccosh(z))-logcosh(degree*alpha)
    else:
        B = i*np.sqrt(i*i-32**2)/32**2
        rate += L*(B-np.sqrt(np.maximum(0,(B-v)*(B+v))))
        mgf += logcosh(T*L*np.hypot(B,17*np.sin(phi)))-logcosh(T*L*B)
print('periodic sweep min %.7f, finite-T sampled directional cost %.7f' %
      (rate.min(), (1+mgf.max()/T)/17))
assert rate.min()>1 and (1+mgf.max()/T)/17<0.746
