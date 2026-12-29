"""Table 6: coefficient of a^4 in the frequency, measured on a window centred at t = 400."""
from nonlocal_wave import Kernel, exact, measure

if __name__ == "__main__":
    print("beta   Omega_4   measured, a_0 = 0.3 and 0.2")
    for b in (.3, .5, .75):
        k = Kernel("negative", 1.4, b); r = []
        for a in (.3, .2):
            t, u = exact(k, a, 500, .01); W, A = measure(t, u, k.w, 400); r.append((W - k.frequency(A))/A**4)
        print("%.2f   %.3f    %.3f   %.3f" % (b, k.Omega4, *r), flush=True)
