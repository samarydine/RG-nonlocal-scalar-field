"""Table 5, and the other numbers of Sec. 8.3 and Sec. 6.5."""
import numpy as np
from scipy.optimize import brentq
from nonlocal_wave import Kernel, exact, oscillators, single_heavy_field
import nonlocal_wave

measure = lambda *p: nonlocal_wave.measure(*p, periods=8)          # shorter window, for the values at early times

if __name__ == "__main__":
    print("(a(t)/a_RG(t) - 1)/a_0^2 at t = 100, 600, 6000, and largest absolute value on [55, 6000]")
    for b, a in ((.5, .6), (.5, .4), (.5, .25), (.3, .4), (.75, .4)):
        k = Kernel("negative", 1.4, b); t, u = exact(k, a, 6100); r = lambda s: (measure(t, u, k.w, s)[1]/k.a_rg(a, s) - 1)/a**2
        g = [r(s) for s in np.r_[55, 70, 100, 150, np.geomspace(200, 6000, 25)]]
        print("beta = %.2f  a_0 = %.2f   %5.2f  %5.2f  %5.2f   %.2f" % (b, a, r(100), r(600), r(6000), max(map(abs, g))), flush=True)
        if (b, a) == (.5, .4):
            T = (55, 100, 606, 1900, 2880); X = [k.Gamma*a**4*s for s in T]
            print("   t =", T, " exact:", *("%.3f" % measure(t, u, k.w, s)[1] for s in T), " flow:", *("%.3f" % k.a_rg(a, s) for s in T),
                  " series, order 1:", *("%.2f" % (a*(1 - x/4)) for x in X), " order 2:", *("%.2f" % (a*(1 - x/4 + 5*x*x/32)) for x in X))
            t, u = exact(k, a, 2000, heavy=single_heavy_field(k)); print("   one heavy field, t = 55 and 1900:", *("%.3f" % measure(t, u, k.w, s)[1] for s in (55, 1900)))
    m2 = brentq(lambda m: Kernel("negative", m).w**2 - .05, 1.0005, 1.3); k = Kernel("negative", m2); H = oscillators(k)
    print("third harmonic below the threshold, 3 omega_* = %.2f: largest |a(t) - a_0|/a_0^3 up to 2/a_0^4" % (3*k.w))
    for a in (.3, .2, .15):
        T = 2/a**4; t, u = exact(k, a, T + 200, .02, H)
        print("   a_0 = %.2f   %.2f" % (a, max(abs(measure(t, u, k.w, s)[1] - a) for s in np.linspace(200, T, 9))/a**3), flush=True)
