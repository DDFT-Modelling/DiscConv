[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25505249.svg)](https://doi.org/10.5281/zenodo.25505249)
[![Hippocratic License HL3-BDS-CL-FFD-LAW-MEDIA-MIL-SV](https://img.shields.io/static/v1?label=Hippocratic%20License&message=HL3-BDS-CL-FFD-LAW-MEDIA-MIL-SV&labelColor=5e2751&color=bc8c3d)](https://firstdonoharm.dev/version/3/0/bds-cl-ffd-law-media-mil-sv.html)

# DiscConv
Newtonian potential of the indicator function of a disc intersection $● := \mathrm{B}[0;1]\cap \mathrm{B}[x;\varepsilon]$

### How do I run tests? ###
 
1. Create and activate a Python environment (e.g. via `venv` or `conda`) with Python ≥ 3.10.

2. Install the required Python libraries:
   ```bash
   pip install numpy scipy sympy mpmath matplotlib
   ```

The experiments were run using:

* `Python 3.13.12`
* `NumPy 2.4.3`
* `SymPy 1.14.0`
* `mpmath 1.3.0`
* `SciPy 1.18.0`
* `MatplotLib 3.10.8`

3. Open the Jupyter notebooks in numerical order and execute all cells. Each notebook reproduces and validates a specific part of the analyses as described in the data availability statement of the accompanying document.


---

## Notebooks in this folder

The numerical experiments in the note are organised into nine notebooks:

1. [`1 - Disc Integral.ipynb`](1%20-%20Disc%20Integral.ipynb)
   Derives and tests the closed-form expression
   $K \ast \mathbf{1}_{●}(x) = \frac{1}{4}\big(|x|^2 - 1\big)$
   for the Newtonian potential of the unit disc.

   * Provides an alternative derivation of equation (5) using a log–cosine integral.
   * Compares the analytic formula against direct SciPy quadrature.

2. [`2 - Convolution inside disc.ipynb`](2%20-%20Convolution%20inside%20disc.ipynb)
   Focuses on the *nested–intersection* regime $a \in [0,1-\varepsilon]$ and on the branch where the intersection is itself a disc.

   * Numerically checks equation (6).
   * Symbolically derives the link between the dilogarithm and the log–cosine integrand using SymPy.
   * Numerically validates the intermediate identities (e.g. (16) and (17)) against quadrature.
   * Implements the representation (12a) and compares it with several quadrature methods.

3. [`3 - Direct F and error.ipynb`](3%20-%20Direct%20F%20and%20error.ipynb)
   Studies the *partial–overlap* regime $|x|\in (1-\varepsilon,1+\varepsilon]$ and the alternative expression for $F_\varepsilon$.

   * Symbolically verifies identities such as (24) and (25).
   * Implements the closed form (20) and tests it against:

     * the original integral definition,
     * the representation (12a), and
     * different quadrature schemes.
   * Visualises scaling and numerical errors across the overlap region.

4. [`4 - G - Computation.ipynb`](4%20-%20G%20-%20Computation.ipynb)
Implements $G$ in extended precision and compares it against the unscaled quadrature of equation (12). Tests are run for $a \in [0,1]$, where the quadrature can be related directly to the function evaluation. 
Additional tests cover the limiting case $\|x\| = 1$: 

   * implements the expansion from Lemma 5 and the exact alternative formula from Corollary 1, 
   * computes the approximation error, and depicts the observed $\varepsilon^5$ rate.

5. [`5 - $\varphi$ - Extended precision.ipynb`](5%20-%20$\varphi$%20-%20Extended%20precision.ipynb)
 Implements the intersection angle $\varphi_\varepsilon$ and its asymptotic expansion in extended precision. Computes the approximation error and confirms the cubic behaviour as described in Corollary 2.
 
 
6. [`6A - F - Extended precision.ipynb`](6A%20-%20F%20-%20Extended%20precision.ipynb)
 Implements $F_\varepsilon$ in extended precision from the branching in equation (35). Produces Figures 3 and Figure 4. Additional experiments: 
 
   * compares the exact $F_\varepsilon$ against the asymptotic approximation $H$; 
   * measures the approximation error rate; 
   * computes the asymmetry deviation index (48) and shows convergence to $0$; 
   * a numerical convergence test on the zero of $F_\varepsilon$.

6. [`6B - F - High double.ipynb`](6B%20-%20F%20-%20High%20double.ipynb)
 Contrasts extended-precision $F_\varepsilon$ against double-precision implementation and the asymptotic approximation $H$. Shows that a safe floating-point implementation is only usable for $\varepsilon \geq 10^{-5}$ with growing rounding error, whereas the asymptotic approximation reproduces the limiting behaviour even below machine precision. The error between extended-precision $F_\varepsilon$ and the floating-point asymptotic approximation decays at the same rate as the extended-precision comparison, down to machine precision.

7. [`7A - E - Extended precision.ipynb`](7A%20-%20E%20-%20Extended%20precision.ipynb)
 Implements $E_\varepsilon$ of Theorem 1 in extended precision and produces Figure 5. Further plots show the scaling on $[-\varepsilon,\varepsilon]$ against $\varepsilon^2\log\varepsilon^2$ and against $E_\varepsilon(0)\,|\log\varepsilon|$. Error tests compare against equation (39), with the integral approximated by tanh–sinh (doubly exponential) quadrature.

7. [`7B - E - High double.ipynb`](7B%20-%20E%20-%20High%20double.ipynb)
 Implements $E_\varepsilon$ in floating point from the asymptotic expansion in Theorem 3. Reproduces Figure 7A for $\varepsilon \in [\mathrm{e^{-14}},\mathrm{e^{-3}}]$, adds plots comparing the approximation against the extended-precision version, and provides a table of approximation errors.

---

### Additional code

Beyond the notebooks, the repository also contains:

* [`Conv_Intersection.py`](Conv_Intersection.py) A **Python module** for evaluating $E_\varepsilon$ as a radial function using a stable computation. A keyword is available to also employ the asymptotic expansion. The code permits $a$ to be vector-based. Intended for use in nonlocal PDE solvers and error–analysis experiments.
* [`Conv_Disc_Intersection.m`](Conv_Intersection.m) A **Matlab implementation** of the same radial evaluation, mirroring the Python interface.

To run the latter, you can test
```
% Restricted-range example for E_np
% a ∈ [1-2ε, 1+2ε], ε = 1e-2

epsilon = 1e-3;

% Dense sampling near the transition
a = linspace(1 - 2*epsilon, 1 + 2*epsilon, 1e4);

% Exact version
E_exact = Conv_Disc_Intersection(a, epsilon, false);

% Asymptotic version (optional, to compare)
E_asymp = Conv_Disc_Intersection(a, epsilon, true);

% Plot
figure;
plot(a, E_exact, 'LineWidth', 2, 'Color', 'red'); 
hold on;
plot(a, E_asymp, '--', 'LineWidth', 3, 'Color', 'k');
xlabel('Norm of radial point $a = \|x\|$', 'Interpreter','latex');
ylabel('Convolution value $E_\varepsilon (a)$', 'Interpreter','latex');
title('$E_\varepsilon$ near $a \approx 1 \pm \varepsilon$; with $\varepsilon = 10^{-3}$', 'Interpreter','latex');
legend('Exact', 'Asymptotic', 'Location', 'best');
grid on;
```



---

### Reference

If you use this code in your work, please cite:

> A. Miniguano-Trujillo, *The Newtonian kernel at the intersection of two discs*, 2026.
