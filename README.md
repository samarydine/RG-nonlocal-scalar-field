# Renormalization group and long-time behaviour of nonlocal scalar φ⁴ theory

Programs for the article *Renormalization group and long-time behaviour of nonlocal scalar φ⁴ theory* by Dine Ousmane Samary (2026). They compute the numbers quoted in the article and draw its figures. The theorems are proved by hand: no proof depends on these programs.

## The question

When heavy fields are eliminated from a scalar φ⁴ theory, the classical equation of the light field has a memory. The article studies the solution of this equation at long times, for a wave of small amplitude a₀. The amplitude obeys a flow equation, whose scale is the time. Its solution is

    a(t) = (a₀⁻⁴ + Γ t)^(-1/4),    Γ = (3 λ² Z / 8 ω*) Im(-1/f(3 ω*)).

The programs solve the exact equation with its memory, and compare the result with the flow equation and with the local equation (7.1) of the article.

## Use

    pip install -r requirements.txt
    python3 run_all.py

This takes about four minutes. The output is written in `results/output.txt` and the figures are drawn in `figures/`. Each program can also be run alone, for example `python3 programs/table6_frequency.py`.

| Program | Part of the article |
|---|---|
| `programs/symbolic_checks.py` | formulas of Secs. 3, 5, 6 and 7, checked with computer algebra |
| `programs/table3_direct_expansion.py` | Table 3 (Sec. 6.5) |
| `programs/table4_first_scale.py` | Table 4 and the test of universality (Sec. 8.2) |
| `programs/table5_all_times.py` | Table 5, the other numbers of Sec. 8.3, and the values of Fig. 1 |
| `programs/table6_frequency.py` | Table 6 (Sec. 8.4) |
| `programs/table7_local_equation.py` | Table 7 and the value of Γ read on the solution (Sec. 8.5) |
| `programs/stability.py` | growth rates of Sec. 7.4 |
| `programs/second_method.py` | some numbers of Tables 4, 5 and 7, computed with a second method |

| Other file | Content |
|---|---|
| `programs/nonlocal_wave.py` | functions used by the other programs |
| `figures.py` | draws the three figures |
| `figures/` | the figures of the article |
| `results/output.txt` | output of `run_all.py` |

| Figure | File |
|---|---|
| 1 | `figure_gain.png` |
| 2 | `figure_limit.png` |
| 3 | `figure_local.png` |

Tables 1 and 2 of the article contain no numerical result.

## Method

The exact equation is solved in two ways.

1. The field is a sum of oscillators, by the decomposition (2.10). The free motion of each oscillator is computed exactly, and the force -λφ³ is applied at each time step. This method is of order two. Here it is used for all the tables and figures.
2. The field φ is coupled to several thousand heavy fields, and the equations are local. They are solved with a method of order four. This is the method of Sec. 8.1 of the article. Here it is used in `second_method.py`, as a check.

The amplitude and the frequency are read with a Fourier transform on a window of 8 or 12 periods. No parameter is adjusted. The last digit printed can differ by one unit from the article, because it depends on the method, on the time step and on the window.

## Notation

The units are Λ = 1, and g = λ = 1.

| Programs | Article |
|---|---|
| `k.w`, `k.Z`, `k.b1` | ω*, Z, b₁ |
| `k.Gamma`, `k.Omega4` | Γ, Ω₄ |
| `k.f3`, `k.S(M)` | f(3ω*), S(M) |
| `k.a_rg(a0, t)` | amplitude (3.21) |
| `m2` | m² |
| `power` | β for the kernel (2.6), α for the kernel (2.7) |
| `"negative"`, `"positive"`, `"loop"` | kernels (2.6), (2.7) and (2.8) |
| `M`, `mu` | frequency and weight of the oscillators in (2.10) |
| `s`, `c2` | squared masses and squared coupling constants of the heavy fields |
