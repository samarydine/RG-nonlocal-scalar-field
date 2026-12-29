"""Table 3: error of the direct expansion and of the flow equation, kernel (6.1)."""
import numpy as np
from nonlocal_wave import Kernel, exact, oscillators

if __name__ == "__main__":
    k = Kernel("negative", 1.4, .5); H = oscillators(k)
    print("kernel (6.1): omega_* = %.3f, Z = %.3f, b_1 = %.3f, Gamma = %.3f, v_* = %.2f" % (k.w, k.Z, k.b1, k.Gamma, k.Gamma**-.25))
    print("a_0   a_0^2 t   x     E(x)   direct/a_0  flow/a_0")
    for a in (.2, .1):
        t, u = exact(k, a, 10.5/a**2, .01, H); flow = abs(u - a*np.cos(k.frequency(a)*t))
        third = 2*((a/2)**3/k.f3*np.exp(-3j*k.w*t)).real
        direct = abs(u - (a*np.cos(k.w*t) - k.b1*a**3/4*t*np.sin(k.w*t) + third))
        for q in (1, 2, 5, 10):
            x = k.b1*q/4; j = t < q/a**2
            print("%.1f   %4d   %5.2f   %5.2f   %7.3f    %7.4f" % (a, q, x, np.hypot(1 - np.cos(x), x - np.sin(x)), direct[j].max()/a, flow[j].max()/a), flush=True)
