"""Finite tests of the sine transform, translated probes and the kink integral."""
from cmath import exp
from math import cos, fsum, log, pi, sin, sqrt

from check_zero_pairs import bump, window


def test_sine():
    density = 0.8
    extent, step = 512, 1/64
    grid = [(i+0.5)*step for i in range(int(extent/step))]
    values = [(sin(pi*density*v)/(pi*v))**2 for v in grid]
    for omega in (0, 2, 2*pi*density, 7):
        repulsion = 2*step*fsum(f*cos(omega*v) for f, v in zip(values, grid))
        expected = min(density, omega/(2*pi))
        assert abs(density-repulsion-expected) < 0.0005


def probes(n):
    # g, g(a-1), g(a-2) are translates of one grid. Use the same nodes.
    nodes = [0.75+0.4*((i+0.5)/n-0.5) for i in range(n)]
    masses = [0.4/n*bump(5*(a-0.75)) for a in nodes]
    def moment(fun):
        return fsum(m*fun(a) for a, m in zip(nodes, masses))
    ratio = moment(lambda a: log((a+1)/a))/moment(lambda a: log((a+2)/(a+1)))
    coeff = (-1, 1+ratio, -ratio)
    assert abs(fsum(coeff)) < 1e-14
    assert abs(moment(lambda a: fsum(c*log(a+k) for k, c in enumerate(coeff)))) < 1e-12
    kink = -moment(log)
    assert kink > 0
    def kernel(d):
        return sum(m*sum(c*exp(2j*pi*(a+k)*d) for k, c in enumerate(coeff))
                   for a, m in zip(nodes, masses))
    for d in range(41):
        assert abs(kernel(d)) < 1e-12
    return ratio, kink, kernel


def kink_integral(x, scale, kernel):
    # Real part after the v-transform. All unscaled mesh widths are 1/scale.
    n = x*scale
    nodes = [(x+(j+0.5)/scale, window(1+(j+0.5)/n)) for j in range(n)]
    nodes = [(t, v) for t, v in nodes if v]
    transform = [kernel(i/scale) for i in range(n)]
    # psi(2*pi*h*b) rises from zero at h*b/X = 1/8 to one at 1/4.
    grid = [(i+0.5)/(4*n) for i in range(4*n)]
    def cutoff(t):
        if t <= 0:
            return 0
        if t >= 1:
            return 1
        return window(1.125+t/8)
    def pair(i, j):
        a, wa = nodes[i]
        b, wb = nodes[j]
        h = sqrt(a*b)
        phase = 2*pi*h*log(a/b)
        value = transform[j-i]
        integral = fsum(cutoff(8*h*z/x-1)*log(z)*(value*exp(1j*phase*z)).real
                        for z in grid)/len(grid)
        return 2*wa*wb*integral
    # The diagonal vanishes. Swapping the two nodes conjugates the integrand.
    return fsum(pair(i, j) for j in range(len(nodes)) for i in range(j))/scale**2


if __name__ == '__main__':
    test_sine()
    ratio, kink, kernel = probes(128)
    refined = probes(512)
    assert max(abs(ratio-refined[0]), abs(kink-refined[1])) < 1e-9
    mass = fsum(window(1+(i+0.5)/2048)**2 for i in range(2048))/2048
    print('moment ratio, kink, predicted slope:', ratio, kink, mass*kink)
    for x in (4, 8, 16):
        actual = kink_integral(x, 10, kernel)
        assert abs(actual-x*mass*kink) < 0.005
        assert abs(actual-kink_integral(x, 12, kernel)) < 0.00002
        print('X, kink integral, linear prediction:', x, actual, x*mass*kink)
