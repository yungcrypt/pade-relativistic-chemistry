# M-02: Relativistic Potential Funnel, Scale Hierarchy & Laws 1–4b

- **Linked Theory:** [`T-02`](../theories/T02_relativistic_potential_funnel.md)
- **Code Implementation:** [`src/buddhas_void/atomic.py`](../src/buddhas_void/atomic.py)
- **Tests:** [`tests/test_atomic_math.py`](../tests/test_atomic_math.py), [`tests/test_v6_benchmarks.py`](../tests/test_v6_benchmarks.py)

## 1. Relativistic Potential Funnel Geometry (Section 7)

With $u = Z / 172$ and Coulomb depth $x = Z\alpha \approx Z / 137.035999$:

$$
\tilde{h}(u) = -\left[1 - \sqrt{1 - u^2}\right], \qquad
\left|\frac{d\tilde{h}}{du}\right| = \frac{u}{\sqrt{1 - u^2}}, \qquad
\left|\frac{d^2\tilde{h}}{du^2}\right| = (1 - u^2)^{-3/2}
$$

## 2. First-Principles Derivation of $Z_0(m) = Z_1 / \sqrt{m}$ (Section 8.6)

If the valence orbital radial scale contracts as $r_{\mathrm{rel}}(x) = r_0 [1 + (x/x_1)^2]^{-1}$, then any observable scaling classically as $P \propto r^{\pm m}$ obeys:

$$
P(x) \propto \left[1 + \left(\frac{x}{x_1}\right)^2\right]^{\mp m}
\approx \left[1 + m\left(\frac{x}{x_1}\right)^2\right]^{\mp 1}
= \left[1 + \left(\frac{x}{x_1 / \sqrt{m}}\right)^2\right]^{\mp 1}
$$

Therefore, the empirical crossover scale descends strictly as:

$$
x_0(m) = \frac{x_1}{\sqrt{m}} \iff Z_0(m) = \frac{Z_1}{\sqrt{m}}, \qquad
Z_1 = 189.1, \quad x_1 = 1.380
$$

## 3. Laws 1–4b Functional Forms (Sections 8.1–8.4)

- **Law 1 ($r_e$, $m=1$):** $r_e(g,n,x) = r_{0,g} (n/4)^\beta [1 + (x/x_0)^p]^{-1}$ ($\beta=0.563, x_0=1.397, p=1.538$)
- **Law 2 ($E_{\mathrm{pair}}$, $m=2$):** $E_{\mathrm{pair}}(g,n,x) = E_{0,g} (n/4)^{-\beta} [1 + (x/x_0)^2]$ ($\beta=0.829, x_0=0.963$)
- **Law 3 ($\alpha_D$, $m=3$):** $\alpha_D(g,n,x) = \alpha_{0,g} (n/4)^\beta [1 + (x/x_0)^2]^{-s_g}$ ($\beta=0.799, x_0=0.754$)
- **Law 4b ($E_{\mathrm{coh}}$, $m=4$):**

$$
E_{\mathrm{coh}}(g,n,x) = E_{0,g}\left(\frac{n}{4}\right)^{-s_g\beta}
\left[1 + \left(\frac{x}{x_0}\right)^2\right]^{-s_g}
\left[1 + \Theta(x - x_{\mathrm{crit}}) \cdot w_{\mathrm{SO}}(k)\left(\frac{x}{x_{\mathrm{SO}}}\right)^4\right]^{-1}
$$

with $k = g - 12$, $x_0 = x_{\mathrm{crit}} = 0.690$, $x_{\mathrm{SO}} = 0.754$, $\beta = 0.164$, and zero-parameter closure gate:

$$
w_{\mathrm{SO}}(k) = \begin{cases} 1 - |k - 2|/2, & 1 \le k \le 3 \\ 0, & \text{otherwise} \end{cases}
$$
