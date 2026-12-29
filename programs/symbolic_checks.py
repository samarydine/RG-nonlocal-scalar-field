"""Formulas of Secs. 3, 5, 6 and 7, checked with computer algebra. Each line must say OK."""
import sympy as sp


def check(text, value):
    print(("OK      " if value else "FAILED  ") + text)
    if not value:
        raise SystemExit(1)


def product(p, q):
    """Product of two polynomials in A, Abar with exponentials: {(i, j, m): c} stands for c A^i Abar^j e^(i m omega t)."""
    r = {}
    for (a, b, m), x in p.items():
        for (c, d, n), y in q.items():
            r[a + c, b + d, m + n] = r.get((a + c, b + d, m + n), 0) + x*y
    return r


if __name__ == "__main__":
    t, tau, lam, w = sp.symbols("t tau lambda omega", positive=True); f1, f2 = sp.symbols("f1 f2", real=True); f3 = sp.Symbol("f3")
    I, R = sp.I, sp.Rational; b1 = 3/f1; b2 = I*b1/f3 - I*b1**2*f2/(2*f1); Z = 2*w/f1
    c = -(b1**2*t**2/2 + b2*t)
    check("(3.11)-(3.12): coefficient b_2 of the second order", sp.simplify(I*f1*sp.diff(c, t) - f2*sp.diff(c, t, 2)/2 - 3*(-I*b1*t + 1/f3)) == 0)
    A, B, L, B2, C2 = sp.symbols("A Abar L b2 b2bar"); b = sp.Symbol("b1", real=True)
    A0 = A*(1 + I*L*b*A*B*tau + L**2*(B2*tau - b**2*tau**2/2)*A**2*B**2); A0b = B*(1 - I*L*b*A*B*tau + L**2*(C2*tau - b**2*tau**2/2)*A**2*B**2)
    d = sp.expand(A0 - I*L*b*t*A0**2*A0b - L**2*(b**2*t**2/2 + B2*t)*A0**3*A0b**2
                  - (A - I*L*b*A**2*B*(t - tau) - L**2*(B2*(t - tau) + b**2*(t - tau)**2/2)*A**3*B**2))
    check("(3.14)-(3.15): the renormalized series contains t - tau only", all(sp.simplify(d.coeff(L, n)) == 0 for n in range(3)))
    a, G, X = sp.symbols("a_0 Gamma X", positive=True); arg = (a**-4 + G*t)**R(-1, 4)
    check("(3.21): solution of the flow equation (3.19)", sp.simplify(sp.diff(arg, t) + G*arg**5/4) == 0)
    # proof of Theorem 5.1; units of kappa = lambda b_1/3 and kappa/omega_*
    cube = {(2, 1, 0): 3, (3, 0, -2): 1, (1, 2, 2): 3, (0, 3, 4): 1}; P3 = {(3, 0, -2): R(-1, 2), (1, 2, 2): R(3, 2), (0, 3, 4): R(1, 4)}
    check("(4.8): P_3 removes the oscillating terms of degree three", all(m*x == cube[i, j, m] for (i, j, m), x in P3.items()))
    dA = {n: -I*x for n, x in cube.items()}; dB = {(j, i, -m): I*x for (i, j, m), x in cube.items()}
    s = product({(i - 1, j, m): i*x for (i, j, m), x in P3.items() if i}, dA); u = product({(i, j - 1, m): j*x for (i, j, m), x in P3.items() if j}, dB)
    check("(5.11): coefficient 51/4", sp.simplify(s.get((3, 2, 0), 0) + u.get((3, 2, 0), 0) - R(51, 4)*I) == 0)
    z = sp.Symbol("z"); T1 = f2/(2*f1**2) - Z/(4*w**2); T3 = -1/f3 + Z/(8*w**2)
    check("(5.14): Theta_1(0)", sp.simplify(sp.series(-1/(f1*z + f2*z**2/2) + Z/((w + z)**2 - w**2), z, 0, 1).removeO() - T1) == 0)
    k = lam*b1/3; nu = 3*lam*T1 + 3*k/(2*w)
    check("(5.15): the exact amplitude satisfies the flow equation (3.16)", sp.simplify(I*(27*lam*k*T1 + 3*lam*k*T3 + 51*k**2/(4*w) - 6*k*nu) + lam**2*b2) == 0)
    v = sp.Function("a")(t); y = t**R(1, 4)*v
    check("(6.13): beta function", sp.simplify((t*sp.diff(y, t)).subs(sp.diff(v, t), -G*v**5/4) - y*(1 - G*y**4)/4) == 0)
    check("(6.18): series of the amplitude", sp.series((1 + X)**R(-1, 4), X, 0, 3).removeO() - (1 - X/4 + R(5, 32)*X**2) == 0)
    check("Theorem 7.1: mean value 1/16", sp.integrate(sp.cos(z)**4*sp.sin(z)**2, (z, 0, 2*sp.pi))/(2*sp.pi) == R(1, 16))
    S, W = sp.symbols("S Z", positive=True); g3 = 3*sp.pi*lam**2*W*S/(16*w); K = 2*W**2*g3/w**2; golden = 2*sp.pi*lam**2*(W/(2*w))**3*S/2
    check("(7.5): rate K, equal to three times the golden rule", sp.simplify(K - 3*sp.pi*lam**2*W**3*S/(8*w**3)) == 0 and sp.simplify(K - 3*golden) == 0)
