"""Table 4 and the test of universality in Sec. 8.2."""
import numpy as np
from nonlocal_wave import Kernel, exact, oscillators, single_heavy_field

if __name__ == "__main__":
    A = (.4, .2, .1, .05); print("largest |phi - a_0 cos(Omega t)|/a_0^3 for t < 2/a_0^2, and difference with one heavy field, a_0 = 0.4, 0.2, 0.1, 0.05")
    for b in (.3, .5, .75):
        k = Kernel("negative", 1.4, b); H = oscillators(k); one = single_heavy_field(k); e, d = [], []
        for a in A:
            t, u = exact(k, a, 2/a**2, .01, H); _, y = exact(k, a, 2/a**2, .01, one)
            e.append(abs(u - a*np.cos(k.frequency(a)*t)).max()/a**3); d.append(abs(u - y).max()/a**3)
        print("beta = %.2f   error  %s   difference  %s" % (b, "  ".join("%.2f" % x for x in e), "  ".join("%.2f" % x for x in d)), flush=True)
