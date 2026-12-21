# -*- coding: utf-8 -*-
"""
========================================================================================================================
                      Newtoninan potential at the intersection of B[0;ε] and B[x;1]
========================================================================================================================
Author:  Andrés Miniguano-Trujillo
Date:    17/12/2026
Version: 2.0.0
"""


# Base packages
import numpy  as np
from mpmath import polylog

def to_doubled_array(a):
    """
    - If `a` is an np.ndarray: return it unchanged.
    - If `a` is a number: return a 1-D float64 array of length 1.
    - If `a` is a list (or tuple): return it as a NumPy array.
    """
    if isinstance(a, np.ndarray):
        return np.asarray(a, dtype=np.float64)
    if np.isscalar(a):
        return np.array([a], dtype=np.float64)
    if isinstance(a, (list, tuple)):
        return np.asarray(a).astype(np.float64)
    raise TypeError(f"Unsupported type: {type(a)!r}")
    
# Compute angle
def φ_np(a, ε, safe = True):
    """
        Intersection angle φ(a;ε) ∈ [0,π], specifically   φ_ε(a) = arccos ( (1 - a² - ε²)/(2aε) ).

        Parameters
        ----------
        a : float or np.ndarray
            Radial variable, expected in [1-ε, 1+ε].
        ε : float
            Small scalar parameter.
        safe : bool
            Perform a safe computation of acos(cos(φ)).

        Returns
        -------
        np.ndarray
            Array of φ(a;ε), same shape as `a`.

        Notes
        -----
        * ``arccos`` is ill-conditioned near ±1, i.e. near the two endpoints = 1 ± ε. The endpoint values φ = 0 and φ = π 
          are therefore handled explicitly (masked equality tests), and two further algebraic simplifications are applied 
          when a² is close to 1 ± ε² (where cos(φ) is close to  -ε/√{1+ε²} resp. 0.
        * The tolerance `þ = 1e-13` is used with `np.isclose(..., atol=þ, rtol=þ)`.
        * The final `np.arccos` is clipped to [-1, 1] via `np.clip` as a round-off safety net.
    """
    þ = 1e-13    # Threshold for equality

    a   = to_doubled_array(a)
    out = np.zeros_like(a)

    # -------------------------------------------------------------------
    # The general case is the fallback; the special cases overwrite it
    # -------------------------------------------------------------------
    if safe:
        # Since φ(a;ε) ∈ [0,π], cos φ ∈ [-1,1] but sin φ ∈ [0,1]
        # C = 1 - a² + ε²,    c = 2 a ε,    S = √ c² - C² = √ (2 a ε)² - (1 - a² + ε²)² = c √ 1 - (C/c)² ≥ 0
        # tan φ = sin φ / cos φ = (C/c) / (S/c) = C/S = atan2(S,C)
        
        # On the other hand, we can also write a = 1 + δ with δ ∈ [-ε,ε]
        # Thus: C = -(δ² + 2δ + ε²) and S² = (2aε - C)(2aε + C)
        
        δ  = a - 1.0

        # C = (2aε) cos φ   avoiding division
        C = -(δ * (2.0 + δ) + (ε * ε))
        
        # S² = (2aε)² sin² φ, factored to avoid cancellation
        # S² = ((a + ε)² − 1)(1 − (a − ε)²) = (a+ε−1)(a+ε+1)(1−a+ε)(1+a−ε)
        ap = a + ε
        am = a - ε
        S2 = (ap - 1.0) * (ap + 1.0) * (1.0 - am) * (1.0 + am)
        np.maximum(S2, 0.0, out = S2);

        out[...] = np.arctan2(np.sqrt(S2), C)
        
    else:
        with np.errstate(divide="ignore", invalid="ignore"):
            cos  = 1.0 - a * a - ε * ε
            cos /= (2.0 * a * ε)
        # Round-off guard: cos may land just outside [-1, 1] near endpoints
        out[...] = np.arccos(np.clip(cos, -1.0, 1.0))

    # -------------------------------------------------------------------
    # Special cases: Each mask overwrites `out` at affected entries only
    # -------------------------------------------------------------------
    m = [(a == 1.0), (a == 1.0 - ε), (a == 1.0 + ε), 
          np.isclose(a * a, 1.0 - ε * ε, atol=þ, rtol=þ), np.isclose(a * a, 1.0 + ε * ε, atol=þ, rtol=þ) ]
    
    if m[0].any():
        # cos φ = -ε/2
        out[m[0]] = np.arccos(-0.5 * ε)
        
    if m[1].any():
        # cos φ =  1
        out[m[1]] = 0.0
    
    if m[2].any():
        # cos φ = -1
        out[m[2]] = np.pi
    
    if m[3].any():
        # cos φ = 0
        out[m[3]] = 0.5 * np.pi
    
    if m[4].any():
        # cos φ = -ε/sqrt(1 + ε²)
        out[m[4]] = np.arctan(ε) + 0.5 * np.pi

    return out

# Define Li_2(z) (extends beyond 1 from spence)
_Li_2 = np.frompyfunc(lambda z: polylog(2, z), 1, 1)
Li_2  = lambda z: np.asarray(_Li_2(z), dtype=np.complex128)

# Additional integrals
def F_np(a, ε):
    """
        Auxiliary function F_ε(a, φ(a;ε)), for a ∈ (1-ε, 1+ε).

        Parameters
        ----------
        a : float or np.ndarray
            Radial variable, must lie in (1-ε, 1+ε).
        ε : float
            Small scalar parameter.

        Returns
        -------
        np.ndarray
            F_ε(a, φ(a;ε)), same shape as `a`.

        Notes
        -----
        * **Endpoint early return.** At a = 1 ∓ ε, the mass vanishes and F = 0; this is enforced by a masked equality test.
        * **Cancellation warning.** This function only computes F faithfully; it does not stabilise it.
    """
    þ = 1e-13    # Threshold for equality

    a   = to_doubled_array(a)
    out = np.zeros_like(a)

    # ------------------------------------------------------------------
    # Masks — disjoint and exhaustive on the expected input domain
    # ------------------------------------------------------------------
    m_end = np.isclose(a, 1.0 - ε, atol=þ, rtol=þ) | np.isclose(a, 1.0 + ε, atol=þ, rtol=þ)
    m_bulk = ~m_end

    # Endpoints: F = 0 exactly (leave `out` at zero)
    if not m_bulk.any():
        return out

    # If there are interior points, we proceed
    δ     = (ε - (a - 1.0)) * (ε + (a - 1.0))    # Sterbenz lemma: (½) < a < (3/2) < 2: d = (a-1) is exact
    a_int = a[m_bulk]
    δ_int = δ[m_bulk]
    
    # An extra mask:
    m_centre = np.isclose(a_int, 1.0, atol=þ, rtol=þ)

    # ------------------------------------------------------------------
    # ψ in the bulk: arccos(½ √(δ/a)), well-conditioned for argument ≤ ½
    # ------------------------------------------------------------------
    δ_int = np.maximum(δ_int, 0.0)                        # round-off guard at exact endpoints
    
    arc_ψ = 0.5 * np.sqrt(δ_int / a_int)
    if m_centre.any():
        arc_ψ[m_centre] = 0.5 * ε
        
    ψ_int = np.arccos(arc_ψ)                              # avoids one subtraction and equivalent to π/2 - asin(…)

    # ------------------------------------------------------------------
    # G_end: continuous at a = 1 (both branches give 0 there)
    # ------------------------------------------------------------------
    G_end = np.where(a_int < 1.0, np.pi * (1.0 - a_int * a_int), -2.0 * np.pi * np.log(a_int))

    # ------------------------------------------------------------------
    # Assemble F
    # ------------------------------------------------------------------
    out[m_bulk] = 0.125 * (G_np(a_int, ψ_int) - G_end) / np.pi

    return out

def G_np(a, ϕ):
    """
        Continuous function G(a;ϕ) for ϕ ∈ [0,π] and  a ∈ (1-ε, 1+ε):
        
            G(a;ϕ) = 2 Im( Li_2 (-a e^{2iϕ}) )
                        + (1-a²) [2ϕ - Arg(1 + a e^{2iϕ}) ]  + a[2 - log((a-1)^2 + 4a cos² ϕ) ] sin(2ϕ)
        
        where `Arg(1 + a e^{2iϕ})` is the continuous branch of `arctan(a sin(2ϕ) / (1+a cos(2ϕ) ))`.

        Parameters
        ----------
        a : float or np.ndarray
            Radial variable.
        ϕ : float or np.ndarray
            Angle, expected in [0,π]. Must be of the same size as a.

        Returns
        -------
        np.ndarray
            G(a;ϕ), same broadcast shape as `(a,ϕ)`.

        Notes
        -----
        * **Branch cut of Li.** The argument `z = -a e^{2iϕ}` lies on the dilog branch cut [1, ∞) when ϕ = π/2 and a ≥ 1.
          The imaginary part of Li jumps by 2π log a across the cut; continuity of G requires a consistent one-sided 
          evaluation. This is the reason for the explicit `4ϕ = 2α + π` special case at a > 1, and for the 
          `a = 1, cosϕ = 0` early return.
        * **Stable log argument.** The spec's `1 + a^2 + 2a cos2ϕ` is evaluated as `(a-1)^2 + 4a cos²ϕ`, 
          a sum of two non-negative terms. Near `ϕ = π/2` and `a ≈ 1` this avoids the catastrophic cancellation.
    """
    þ = 1e-13

    a, ϕ = np.broadcast_arrays(np.asarray(a, dtype=np.float64), np.asarray(ϕ, dtype=np.float64))
    out  = np.empty(a.shape, dtype=np.float64)

    # ------------------------------------------------------------------
    # Angular quantities, with exact overrides at the special angles
    # ------------------------------------------------------------------
    cosϕ  = np.cos(ϕ)
    cos2ϕ = np.cos(2.0 * ϕ)
    sin2ϕ = np.sin(2.0 * ϕ)

    m_2ϕ_π = np.isclose(2.0 * ϕ, np.pi, atol=þ, rtol=þ)   # ϕ ≈ π/2
    m_ϕ_0  = np.isclose(ϕ,       0.0,   atol=þ, rtol=þ)   # ϕ ≈ 0

    cosϕ[m_2ϕ_π]  = 0.0;  cos2ϕ[m_2ϕ_π] = -1.0;  sin2ϕ[m_2ϕ_π] = 0.0
    cosϕ[m_ϕ_0]   = 1.0;  cos2ϕ[m_ϕ_0]  =  1.0;  sin2ϕ[m_ϕ_0]  = 0.0

    # ------------------------------------------------------------------
    # Masks, in priority order (later branches override earlier ones
    # only when their mask fires and the earlier did not)
    # ------------------------------------------------------------------
    m_a1      = np.isclose(a, 1.0, atol=þ, rtol=þ)
    m_ϕ0      = m_ϕ_0
    m_cosϕ0   = np.isclose(cosϕ, 0.0, atol=þ, rtol=þ)

    # Case A: a ≈ 1
    m_A       = m_a1 & ~m_cosϕ0
    m_A_zero  = m_a1 &  m_cosϕ0

    # Case B: a > 1 and 4ϕ ≈ 2α + π
    α = np.where(a > 1.0, np.arcsin(np.where(a > 1.0, 1.0 / a, 1.0)), 0.0)
    m_B = (a > 1.0) & ~m_a1 & np.isclose(4.0 * ϕ, 2.0 * α + np.pi, atol=þ, rtol=þ)

    # Case C: ϕ ≈ 0 (and not a ≈ 1, not B)
    m_C = m_ϕ0 & ~m_a1

    # Case D: general (everything else)
    m_D = ~(m_A | m_A_zero | m_B | m_C)

    out[m_A_zero] = 0.0

    # ------------------------------------------------------------------
    # Case A: a ≈ 1, cosϕ ≠ 0
    #   G = 2 Im Li(-e^{2iϕ}) + 2(1 - log(2|cosϕ|)) sin2ϕ
    # ------------------------------------------------------------------
    if m_A.any():
        z_A  = -np.exp(2j * ϕ[m_A])
        G_A  = 2.0 * Li_2(z_A).imag
        G_A += 2.0 * (1.0 - np.log(2.0 * np.abs(cosϕ[m_A]))) * sin2ϕ[m_A]
        out[m_A] = G_A

    # ------------------------------------------------------------------
    # Case C: ϕ ≈ 0 (any a) -> 0
    # ------------------------------------------------------------------
    out[m_C] = 0.0

    # ------------------------------------------------------------------
    # Case B: a > 1, 4ϕ ≈ 2α + π
    #   G = 2 Im Li(z) + (1-a²)α + (2 - log(a²-1))√(a²-1)
    # ------------------------------------------------------------------
    if m_B.any():
        a_B  = a[m_B]
        ϕ_B  = ϕ[m_B]
        α_B  = α[m_B]
        z_B  = -a_B * np.exp(2j * ϕ_B)
        T_1  = 2.0 * Li_2(z_B).imag
        T_2  = (1.0 - a_B * a_B) * α_B
        T_3  = (2.0 - np.log(a_B * a_B - 1.0)) * np.sqrt(a_B * a_B - 1.0)
        out[m_B] = T_1 + T_2 + T_3

    # ------------------------------------------------------------------
    # Case D: general formula
    #   T_1 = 2 Im Li(-a e^{2iϕ})
    #   T_2 = (1-a²) (2ϕ - arg(1 + a e^{2iϕ}))
    #   T_3 = a (2 - log((a-1)² + 4a cos²ϕ)) sin2ϕ,  zeroed when sin2ϕ ≈ 0
    # ------------------------------------------------------------------
    if m_D.any():
        a_D    = a[m_D]
        ϕ_D    = ϕ[m_D]
        cosϕ_D = cosϕ[m_D]
        sin2ϕ_D = sin2ϕ[m_D]

        z_D  = -a_D * np.exp(2j * ϕ_D)
        T_1  = 2.0 * Li_2(z_D).imag

        ang  = np.angle(1.0 - z_D)
        T_2  = (1.0 - a_D * a_D) * (2.0 * ϕ_D - ang)

        l_a  = (a_D - 1.0) * (a_D - 1.0) + 4.0 * a_D * (cosϕ_D * cosϕ_D)
        T_3  = a_D * (2.0 - np.log(l_a)) * sin2ϕ_D
        T_3[np.isclose(sin2ϕ_D, 0.0, atol=þ, rtol=þ)] = 0.0

        out[m_D] = T_1 + T_2 + T_3

    return out


# Stable version of E
def E_np(a, ε, asymp: bool = False):
    """
        Stable evaluation of the kernel E_ε(a).

        For a radius a ∈ [0, +∞) and a small parameter ε > 0, this returns
        
            E_ε(a) =
            (1/4)
            {
                ε² (log(ε²) - 1)                            a ∈  [0, 1 - ε],
                (1/π) (π-φ) ε² (log(ε²) - 1) + 8 F_ε(a,φ)   a ∈  (1 - ε, 1 + ε),
                0                                           a ∈  [1 + ε, ∞),
            }
        
        with the intersection angle φ = φ(a;ε) defined in φ_np and F_ε as defined in F_np.

        Parameters
        ----------
        a : float or np.ndarray
            Radial variable, scalar or array. Values may lie anywhere in [0, +∞); only the three regimes above are used.
        ε : float
            Small parameter, typically ε < 0.5. Must be a scalar.
        asymp : bool, optional
            If ``True``, the middle regime is evaluated using the asymptotic expansion E_expansion(λ, ε) 
            (mapped to λ = (a - (1-ε))/(2ε) ∈ [0,1]) instead of the exact formula. Recommended for small ε < 1e-6.

        Returns
        -------
        np.ndarray
            Array of the same shape as `a`, holding E_ε(a) element-wise.

        Notes
        -----
        * **Scaling.** The outer factor 1/4 is applied once, at the end. Consequently `E_expansion(λ, ε)` returns 4E_ε.
    """
    # Preprocess a, ε
    a = to_doubled_array(a)
    ε = to_doubled_array(ε).item()

    # ---------------------------------------------------------------
    # Regime masks (disjoint)
    # ---------------------------------------------------------------
    mask_inner  = (a <= 1.0 - ε)          # a ∈ [0, 1-ε]
    mask_outer  = (a >= 1.0 + ε)          # a ∈ [1+ε, ∞)
    mask_middle = ~(mask_inner | mask_outer)  # a ∈ (1-ε, 1+ε)

    E = np.zeros_like(a)   # covers a ≥ 1+ε automatically

    # ---------------------------------------------------------------
    # Regime 1: a ∈ [0, 1-ε]  →  ε²(log ε² - 1)
    # ---------------------------------------------------------------
    if mask_inner.any():
        # Stable: ε² * (2 log ε - 1)
        E[mask_inner] = (ε * ε) * (2.0 * np.log(ε) - 1.0)

    # ---------------------------------------------------------------
    # Regime 2: a ∈ (1-ε, 1+ε)
    # ---------------------------------------------------------------
    if mask_middle.any():
        if asymp:
            # Map a to [0, 1] and call the asymptotic expansion.
            # NOTE: E_expansion returns 4E (see Notes).
            λ = (a[mask_middle] - (1.0 - ε)) / (2.0 * ε)
            λ = np.clip(λ, 0.0, 1.0)
            E[mask_middle] = E_expansion(λ, ε)
        else:
            # Fully vectorised exact branch
            a_m = a[mask_middle]
            φ   = φ_np(a_m, ε, safe = True)
            # (π - φ) * ε² (2 log ε - 1) / π + 8 F
            coeff = (np.pi - φ) * (ε * ε) * (2.0 * np.log(ε) - 1.0) / np.pi
            E[mask_middle] = coeff + 8.0 * F_np(a_m, ε)

    # ---------------------------------------------------------------
    # Final 1/4 scaling
    # ---------------------------------------------------------------
    E *= 0.25
    return E

# Asymptotic expansion of 4E, written in terms of λ
def E_expansion(λ, ε):
    
    þ = 1e-14    # Threshold for equality
    
    # --- Define the auxiliary functions g_0, g_1, h_1, h_2 ---
    # g_0(λ) = arccos(2λ - 1)
    # g_1(λ) = sqrt(λ(1-λ))
    # h_1(λ) = (1-2λ) * sqrt(λ(1-λ)) / (4π)
    # h_2(λ) = (1-2λ) / (4π) * [ |1-2λ| * arccos(|1-2λ|) - 3*sqrt(λ(1-λ)) ]
    
    g_0 = np.arccos(2*λ - 1.0)
    g_1 = np.sqrt(λ * (1.0 - λ))
    
    β = 1.0 - 2*λ
    ω = np.arccos(np.abs(β))
    
    h_1 = β * g_1 / (4 * np.pi)
    h_2 = (β / (4 * np.pi)) * (np.abs(β) * ω - 3 * g_1)
    
    # --- Common terms ---
    log_ε = np.log(ε)
    ε2 = ε * ε
    ε3 = ε2 * ε
    
    # --- Branch 1: λ != 1/2 ---
    branch_1 = 2 * (g_0 + 8 * np.pi * h_1) * ε2 * log_ε   +   (8 * np.pi * h_2 - g_0) * ε2   -   2 * g_1 * ε3 * log_ε
    
    # --- Branch 2: λ = 1/2 (exact special case) ---
    branch_2 = 2 * g_0 * ε2 * log_ε   -   g_0 * ε2   +   (1/3 - 2 * g_1) * ε3 * log_ε
    
    # --- Select the branch (Create a boolean mask if λ is an array) ---
    # We use a tolerance to check λ ≈ 1/2, because exact equality is risky with floats.
    mask_center = np.abs(λ - 0.5) < þ
    # Alternative: np.isclose(λ, 0.5, atol=þ, rtol=þ)
    
    # Get result on the right values
    result = np.where(mask_center, branch_2, branch_1) / np.pi
    
    return result



__all__ = ["E_np"]


