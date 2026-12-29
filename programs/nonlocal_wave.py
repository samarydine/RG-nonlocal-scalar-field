"""Common functions: kernels, exact solution by two methods, local equation, measure of the amplitude.

Units: threshold Lambda = 1, coupling constants g = lambda = 1. Equation numbers are those of the article.
Kernels: "negative" (2.6), "positive" (2.7), "loop" (2.8).
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_jacobi


# ---------------------------------------------------------------- kernels
def f(name, omega, m2, power=.5, eps=0.):
    """The function f(omega) of (2.1); eps > 0 gives the retarded value above the threshold."""
    z = np.asarray(omega, complex)**2 + 1j*eps
    if name == "negative":
        return z - m2 + (1 - z)**(-power)
    if name == "positive":
        return z - m2 - ((1 - z)**power - 1)
    if name == "loop":                         # closed form of the integral in (2.8)
        r = np.sqrt(1 - 1/z)
        return z - m2 + 2 - r*np.log((r + 1)/(r - 1))
    raise ValueError(name)


class Kernel:
    """Numbers of a kernel that enter the results: omega_*, Z, b_1, Gamma, Omega_4, and the density S(M)."""

    def __init__(self, name, m2, power=.5):
        self.name, self.m2, self.power = name, m2, power
        g = lambda w: f(name, w, m2, power).real
        w = self.w = brentq(g, 1e-4, 1 - 1e-13); h = 1e-4
        f1, f2 = (g(w + h) - g(w - h))/(2*h), (g(w + h) - 2*g(w) + g(w - h))/h**2
        self.Z = 2*w/f1; self.b1 = 3/f1                                            # (2.4), (3.4)
        self.f3 = complex(f(name, 3*w, m2, power, 1e-13))
        self.Gamma = 3*self.Z/(8*w)*(-1/self.f3).imag                              # (3.17)
        self.Omega4 = 3*self.Z/(32*w)*(1/self.f3).real - 9*self.Z**3*f2/(256*w**3)  # (3.18)

    def S(self, M):                                                                # (2.11)
        return 2/np.pi*np.imag(-1/f(self.name, M, self.m2, self.power, 1e-13))

    def frequency(self, a):
        """Frequency at first order, (3.10)."""
        return self.w + 3*self.Z*a*a/(8*self.w)

    def a_rg(self, a0, t):
        """Solution (3.21) of the flow equation."""
        return (a0**-4 + self.Gamma*t)**-.25


def single_heavy_field(k, mass2=4.):
    """Proper frequency and weight of the theory with one heavy field of squared mass mass2, with the omega_* and Z of k."""
    z = k.w**2; g2 = (1/k.Z - 1)*(mass2 - z)**2; m2 = z + g2/(mass2 - z)
    z2 = max(np.roots([-1, mass2 + m2, g2 - mass2*m2]).real)
    return np.array([z2**.5]), np.array([1/(1 + g2/(mass2 - z2)**2)])


# ---------------------------------------------------------------- first method: sum of free oscillators, (2.10)
def oscillators(k, N=6000, top=2.6):
    """Frequencies M and weights dmu(M) = M S(M) dM of the heavy part of the Green function."""
    x, g = np.polynomial.legendre.leggauss(300); x, g = (x + 1)/2, g/2
    s = (np.arange(N) + .5)/N*np.sqrt(top - 1)                                     # M = 1 + s^2 near the threshold
    M = np.r_[1 + s*s, top/x]
    w = M*k.S(M)*np.r_[2*s*np.sqrt(top - 1)/N, top/x**2*g]; j = M < 40
    return M[j], w[j]


def exact(k, a0, T, h=.02, heavy=None):
    """Solution of the exact equation (2.12) with theta = 0. Free rotations and kicks by the force -phi^3; order two."""
    M, mu = oscillators(k) if heavy is None else heavy
    M, mu = np.r_[k.w, M], np.r_[k.Z, mu]; c = np.zeros(len(M), complex); c[0] = a0  # c = q + i q'/M
    turn, kick = np.exp(-1j*M*h), -h*mu/M; c *= np.exp(-1j*M*h/2); n = int(T/h); u = np.empty(n)
    for i in range(n):
        u[i] = c.real.sum(); c.imag += kick*u[i]**3; c *= turn
    return (np.arange(n) + .5)*h, u


# ---------------------------------------------------------------- second method: phi coupled to heavy fields
def heavy_fields(k, N=4000, top=100.):
    """Squared masses, squared couplings, m^2 of the coupled system, and correction of the kinetic term."""
    if k.name == "negative":
        # Gauss-Jacobi rule for s = 1 + q^2, q < 3, and three fields for the rest of the density (rule of the article on local towers)
        b, K = k.power, 3.; x, w = roots_jacobi(N, 0, 1 - 2*b); q = K*(1 + x)/2
        s, c2 = 1 + q*q, 2*np.sin(np.pi*b)/np.pi*(K/2)**(2 - 2*b)*w
        v0 = 1/(1 + K*K); x, w = roots_jacobi(300, 0, b - 1); y = (1 + x)/2
        W = np.sin(np.pi*b)/np.pi*v0**b*2**-b*w*(1 - v0*y)**-b; p0, p = np.zeros_like(y), np.sqrt(W/W.sum()); al, be, Q = [], [], [p]
        for _ in range(3):
            r = y*p; al.append(r @ p); r = r - al[-1]*p - (be[-1]*p0 if be else 0)
            for a in Q:
                r = r - (a @ r)*a
            be.append(np.linalg.norm(r)); p0, p = p, r/be[-1]; Q.append(p)
        e, U = np.linalg.eigh(np.diag(al) + np.diag(be[:-1], 1) + np.diag(be[:-1], -1))
        return np.r_[s, 1/(v0*e)], np.r_[c2, W.sum()*U[0]**2/(v0*e)], k.m2, 0.
    rho = (lambda s: np.sin(np.pi*k.power)/np.pi*(s - 1)**k.power) if k.name == "positive" else (lambda s: np.sqrt(1 - 1/s))
    U = np.sqrt(5.); u = (np.arange(N) + .5)/N*U; s1 = 1 + u*u; w1 = 2*u*U/N*rho(s1)
    x, g = np.polynomial.legendre.leggauss(60); y = (1/6 - 1/top)*(x + 1)/2 + 1/top; w2 = (1/6 - 1/top)*g/2/y**2*rho(1/y)
    x, g = np.polynomial.legendre.leggauss(200); y = (x + 1)/2/top
    s, c2 = np.r_[s1, 1/((1/6 - 1/top)*(np.polynomial.legendre.leggauss(60)[0] + 1)/2 + 1/top)], np.r_[w1, w2]
    return s, c2, k.m2 + (c2/s).sum(), (g/2/top*rho(1/y)).sum()


def exact_fields(k, a0, T, h=.02, N=4000):
    """Solution of the exact equation as a local system with N heavy fields; splitting method of order four."""
    s, c2, m2, tail = heavy_fields(k, N); K = 1 + tail; g = np.sqrt(c2/K); om = np.sqrt(np.r_[m2/K, s])
    q = a0*np.r_[1, g/(s - k.w**2)]; v = 0*q; y1 = 1/(2 - 2**(1/3))
    steps = [(y*h, np.cos(om*y*h/2), np.sin(om*y*h/2)/om, om*np.sin(om*y*h/2)) for y in (y1, 1 - 2*y1, y1)]
    n = int(T/h); u = np.empty(n)
    for i in range(n):
        u[i] = q[0]
        for d, c, a, b in steps:
            q, v = c*q + a*v, c*v - b*q; x = q[0]
            v[1:] += d*g*x; v[0] += d*(g @ q[1:] - x**3/K); q, v = c*q + a*v, c*v - b*q
    return np.arange(n)*h, u


# ---------------------------------------------------------------- local equation and amplitude
def local(k, a0, T, friction=True, h=.02):
    """Solution of the local equation (7.1), with or without its friction; Runge-Kutta method of order four."""
    w2, l, c = k.w**2, k.Z, 4*k.Gamma*friction; force = lambda x, v: -w2*x - l*x**3 - c*x**4*v
    x, v = a0, 0.; n = int(T/h); u = np.empty(n)
    for i in range(n):
        u[i] = x; k1, l1 = v, force(x, v); k2, l2 = v + h/2*l1, force(x + h/2*k1, v + h/2*l1)
        k3, l3 = v + h/2*l2, force(x + h/2*k2, v + h/2*l2); k4, l4 = v + h*l3, force(x + h*k3, v + h*l3)
        x += h/6*(k1 + 2*k2 + 2*k3 + k4); v += h/6*(l1 + 2*l2 + 2*l3 + l4)
    return np.arange(n)*h, u


def measure(t, u, w, t0, periods=12):
    """Frequency and amplitude of the wave on a window centred at t0 (windowed Fourier transform)."""
    L = np.pi/w*periods; j = (t > t0 - L) & (t < t0 + L); s, y = t[j] - t0, u[j]; H = np.hanning(len(s)); H /= H.sum()
    g = lambda q: 2*abs((H*y*np.exp(1j*q*s)).sum()); q = np.linspace(.85*w, 1.6*w, 601); q0 = max(q, key=g)
    for r in (3e-3, 3e-4, 3e-5):
        q0 = max(np.linspace(q0 - r, q0 + r, 41), key=g)
    return q0, g(q0)
