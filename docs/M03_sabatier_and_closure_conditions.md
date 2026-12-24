# M-03: Stability Bounds, Two-Channel Sabatier Law & Closure Conditions

- **Linked Theories:** [`T-03`](../theories/T03_generalized_subshell_closure.md), [`T-04`](../theories/T04_sabatier_and_ea_boundaries.md)
- **Code Implementation:** [`src/buddhas_void/atomic.py`](../src/buddhas_void/atomic.py)
- **Tests:** [`tests/test_atomic_math.py`](../tests/test_atomic_math.py)

## 1. Phase I Rayleigh Circular-Orbit Stability Bound (Section 2)

For a radial log-periodic perturbation $g_{\mathrm{eff}}(r) = g_{\mathrm{bg}}(r)[1 + \varepsilon_r \cos(2\pi \log_2(r/r_{\mathrm{neck}}) + \phi_0)]$, enforcing $d(r v_{\mathrm{circ}}^2)/dr > 0$ gives:

$$
\varepsilon_r < \frac{2}{\sqrt{4 + (2\pi / \ln 2)^2}} \approx 0.215
$$

## 2. Two-Channel Sabatier Electrocatalysis Law (Section 8.5)

$$
\Delta E_{\mathrm{OH}^*} = b + m \cdot \Delta E_{\mathrm{CO}^*} + c_{\mathrm{node}} \cdot \Theta_{\mathrm{prim}}(n) + A_{\mathrm{rel}} \cdot (Z\alpha)^2
$$

where $\Theta_{\mathrm{prim}}(n) = 1 - \delta_{n,4}$ separates the one-time $3d \to 4d$ primogenic radial-node expansion from iso-geometric $4d \to 5d$ relativistic decoupling ($\Delta a/a \in [-0.2\%, +1.1\%]$, $\Delta(Z\alpha)^2 \approx +0.21$).

## 3. Generalized $j_- = l - 1/2$ Subshell Closure Condition (Section 8.7)

For any orbital manifold $(n, l)$ with $l \ge 1$, the lower-$j$ spin-orbit subshell has capacity:

$$
N_- = 2j_- + 1 = 2l
$$

Solid-state metallic band collapse occurs if and only if:

$$
(l \ge 1) \;\land\; \left(Z \ge Z_0(4) = \frac{Z_1}{2} = 94.55\right) \;\land\; (n - l - 1 \ge 1)
$$

- **Primogenic ($n - l - 1 = 0$):** $4f$ (Sm→Eu) and $5g$ ($Z = 132\text{–}134$) are radially collapsed core shells — no Mott cliff.
- **Non-Primogenic ($n - l - 1 \ge 1$):** $5f$ (Pu→Am, nodes $= 1$), $7p$ (Fl, nodes $= 5$), and $7d$ ($Z \approx 160\text{–}161$, nodes $= 4$) form itinerant bands that undergo relativistic band collapse.
