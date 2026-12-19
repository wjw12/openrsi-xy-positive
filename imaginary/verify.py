"""Independent one-site and finite-volume tests. Python 3, NumPy, SciPy."""
import csv
import math
from pathlib import Path
import sys
import numpy as np
from scipy.special import jv


def lift():
    # Direct quadrature of the oscillatory conditional versus positive circles.
    phi = (np.arange(256)+.5)*(2*np.pi/256)
    worst = 0
    for t in [0,.1,.49,.75]:
        q = np.exp(1j*t*np.cos(phi))
        p = np.ones_like(phi)
        for n in range(1,13):
            p += 4*jv(n,t)*np.cos(n*(np.pi/2-phi))/(jv(0,t)*(3.**n+(-1.)**n/3**n))
        assert p.min()>0 and p.max()<2
        for n in range(-7,8):
            z = np.exp(1j*n*phi)
            ref = (q*z).mean()/q.mean()
            pos = (p*z).mean()*(3.**n+(-1/3)**n)/2
            worst = max(worst,abs(ref-pos))
    print("two-circle maximum mode discrepancy",worst)
    assert worst<5e-11


def series():
    a = 9/64
    l = (10/3)*a+2*a*a/(1-a)
    z = 25*a/36
    d = (10/3)*a+10*a*a/(1-a)-12*z*z/(1-z)
    rho = d*math.exp(l)
    q = 1-a
    c = 4*(math.exp(.125)-1)/(q*(1-1/9))
    bound = -math.log(1-(1-jv(0,.125)**6)*sum(q**i for i in range(6)))/12
    print("intensity, dependency bound, geometric mean work bound",l,rho,1/(1-rho))
    print("density modulation upper bound",c)
    print("phase rate lower bound, loss at L=64",bound,bound*64**3)
    assert rho<.958 and c<.698 and bound>.0086
    # Rational certificates for all three quoted bounds.
    from fractions import Fraction as F
    def upper_exp(x):
        return (sum(x**i/math.factorial(i) for i in range(9))
                + x**9/math.factorial(9)/(1-x/10))
    a0 = F(9,64)
    l0 = F(10,3)*a0 + 2*a0*a0/(1-a0)
    b0 = F(25,36)*a0
    D0 = F(10,3)*a0 + 10*a0*a0/(1-a0) - 12*b0*b0/(1-b0)
    assert D0*upper_exp(l0)<F(958,1000)
    assert 4*(upper_exp(F(1,8))-1)/((1-a0)*F(8,9))<F(698,1000)
    u0 = (1-(1-F(1,256)+F(1,4*256**2))**6)*sum((1-a0)**j for j in range(6))
    assert (u0+u0**2/2+u0**3/3)/12>F(86,10000)
    # Check the expansion identity for random stars. The center-independent
    # part cancels in the log difference, including repeated occurrences.
    rng = np.random.default_rng(827301)
    x = np.exp(2j*np.pi*rng.random((100,6)))
    y = x.copy()
    y[:,0] *= np.exp(1.3j)
    def arg(m):
        return abs(m.mean(1))**2*a
    t,u = arg(x),arg(y)
    expect = np.log(jv(0,2*np.sqrt(t))/jv(0,2*np.sqrt(u)))
    coeff = [1.]
    for k in range(2,25):
        coeff.append(np.dot(coeff,coeff[::-1])/k)
    val = sum(z*(u**n-t**n)/n for n,z in enumerate(coeff,1))
    print("log difference discrepancy",np.max(abs(val-expect)))
    assert np.max(abs(val-expect))<1.e-13


def direct():
    # Independent Haar samples with the ORIGINAL complex phase on 4^3.
    rng = np.random.default_rng(151127)
    blocks=[]
    for _ in range(128):
        x = rng.random((4096,4,4,4))*2*np.pi
        b = sum(np.cos(x-np.roll(x,1,k)) for k in (1,2,3)).sum((1,2,3))
        w = np.exp(1j*b/8)
        diag = np.cos(x-np.roll(x,(1,1),(1,2))).mean((1,2,3))
        blocks.append([w.mean(),(w*b/192).mean(),(w*diag).mean()])
    v = np.array(blocks)
    phase = v[:,0].mean()
    means = v.mean(0)[1:]/phase
    se = ((v[:,1:]-v[:,0,None]*means)/phase).std(0,ddof=1)/np.sqrt(len(v))
    print("Haar 4^3 phase",phase,"bond and diagonal",means,"approx SE",se)
    return means,se


if __name__=="__main__":
    lift()
    series()
    mu,se = direct()
    rows = list(csv.DictReader(Path(sys.argv[1]).read_text().splitlines()))
    assert [int(x['L']) for x in rows]==[4,8,12,16,24,32,48,64]
    for r in rows:
        assert float(r['bond_var'])<=25/9*float(r['draws'])/(float(r['draws'])-1)
        assert float(r['diagonal_var'])<=float(r['draws'])/(float(r['draws'])-1)
    for i,name in enumerate(['average','diagonal']):
        r = rows[0]
        m = complex(float(r[name+'_re']),float(r[name+'_im']))
        e = math.hypot(float(r[name+'_se']),se[i])
        print(name,"P estimate",m,"|difference| / combined SE",abs(m-mu[i])/e)
        assert abs(m-mu[i])<6*e
    print("checks passed")
