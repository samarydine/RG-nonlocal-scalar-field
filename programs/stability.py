"""Sec. 7.4: growth of small perturbations of wave number k around the uniform solution of x'' + x + s x^3 = 0, s = +1 or -1.

These are the units omega_* = |lambda| Z = 1. The rate is the largest Floquet exponent of y'' + (1 + k^2 + 3 s x(t)^2) y = 0.
"""
import numpy as np
from scipy.integrate import solve_ivp


def rates(a, s, k2, n=2000):
    """Floquet exponents for the values k2 of k^2, over the period of x(t)^2."""
    zero = lambda t, y: y[0]; zero.terminal = True; zero.direction = -1
    T = 2*solve_ivp(lambda t, y: [y[1], -y[0] - s*y[0]**3], (0, 10), [a, 0], events=zero, rtol=1e-11, atol=1e-13).t_events[0][0]
    K = len(k2); Y = np.zeros(2 + 4*K); Y[0] = a; Y[2:2 + K] = 1; Y[2 + 3*K:] = 1; h = T/n

    def F(Y):
        x, v = Y[:2]; p, q, dp, dq = Y[2:].reshape(4, K); c = 1 + k2 + 3*s*x*x
        return np.r_[v, -x - s*x**3, dp, dq, -c*p, -c*q]
    for _ in range(n):
        f1 = F(Y); f2 = F(Y + h/2*f1); f3 = F(Y + h/2*f2); f4 = F(Y + h*f3); Y = Y + h/6*(f1 + 2*f2 + 2*f3 + f4)
    p, q, dp, dq = Y[2:].reshape(4, K)
    return np.arccosh(np.maximum(abs(p + dq)/2, 1))/T


if __name__ == "__main__":
    print("lambda < 0: largest rate / a^2 (formula: 3/8 = 0.375) and the value of k^2/a^2")
    for a in (.4, .2, .1):
        k2 = np.linspace(0, 6*a*a, 3001); r = rates(a, -1, k2); print("   a = %.2f   %.4f   %.3f" % (a, r.max()/a**2, k2[r.argmax()]/a**2), flush=True)
    print("lambda > 0: largest rate / a^4 near k^2 = 3, and (k^2 - 3)/a^2; largest rate for k^2 < 6 a^2")
    for a in (.4, .3, .2, .15, .1):
        lo, hi = 3., 3.02 + 2.2*a*a
        for _ in range(4):
            k2 = np.linspace(lo, hi, 4001); r = rates(a, 1, k2); x = k2[r.argmax()]; d = (hi - lo)/60; lo, hi = x - d, x + d
        small = rates(a, 1, np.linspace(.01*a*a, 6*a*a, 1001)).max()
        print("   a = %.2f   %.4f   %.3f   %.1e" % (a, r.max()/a**4, (x - 3)/a**2, small), flush=True)
