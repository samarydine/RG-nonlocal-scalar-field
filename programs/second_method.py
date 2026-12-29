"""Second method (phi coupled to heavy fields, order four), for some numbers of Tables 4, 5 and 7."""
import numpy as np
from nonlocal_wave import Kernel, exact, exact_fields, measure
from table7_local_equation import KERNELS

if __name__ == "__main__":
    print("number: first method, second method")
    for b in (.3, .5, .75):
        k = Kernel("negative", 1.4, b); a = .1; r = []
        for s in (exact, exact_fields):
            t, u = s(k, a, 2/a**2, .005); r.append(abs(u - a*np.cos(k.frequency(a)*t)).max()/a**3)
        print("Table 4, beta = %.2f, a_0 = 0.1:              %.3f  %.3f" % (b, *r), flush=True)
    k = Kernel("negative", 1.4, .5); a = .4; r = [measure(*s(k, a, 3100), k.w, 3000)[1] for s in (exact, exact_fields)]
    print("amplitude, beta = 0.5, a_0 = 0.4, t = 3000:    %.4f  %.4f" % tuple(r), flush=True)
    for name, m2, T in KERNELS:
        k = Kernel(name, m2); r = [measure(*s(k, .4, T + 100), k.w, T)[1] for s in (exact, exact_fields)]
        print("Table 7, %-9s, a_0 = 0.4, t = %d:      %.4f  %.4f" % (name, T, *r), flush=True)
