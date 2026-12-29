"""Table 7, the test of (7.2), and the value of Gamma read on the exact solution (Sec. 8.5)."""
import numpy as np
from nonlocal_wave import Kernel, exact, local, measure

KERNELS = (("negative", 1.4, 1214), ("positive", .384, 4000), ("loop", .3, 3099))

if __name__ == "__main__":
    print("kernel     omega_*  Gamma   a_0    t     exact   flow   local  no friction   (exact/local - 1)/a_0^2   |phi - zeta|/a_0^3   Gamma read")
    for name, m2, T4 in KERNELS:
        k = Kernel(name, m2)
        for a, T in ((.4, T4), (.2, 4000)):
            t, u = exact(k, a, T + 100); tl, y = local(k, a, T + 100); tn, z = local(k, a, T + 100, False)
            e, l, n = (measure(*p, k.w, T)[1] for p in ((t, u), (tl, y), (tn, z))); j = t < 5/a**2
            G = (e**-4 - measure(t, u, k.w, T/2)[1]**-4)/(T/2)
            print("%-9s  %.3f   %.3f   %.1f  %5d   %.3f   %.3f   %.3f   %.3f   %18.2f %23.2f %17.3f" % (name, k.w, k.Gamma, a, T, e, k.a_rg(a, T), l, n,
                  (e/l - 1)/a**2, abs(u[j] - np.interp(t[j], tl, y)).max()/a**3, G), flush=True)
