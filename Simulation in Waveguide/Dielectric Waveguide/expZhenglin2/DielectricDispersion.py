# DielectricDispersion.py
#
# Solve beta for cylindrical dielectric waveguide modes (TE/TM/HE/EH)
# under weakly guiding approximation, using the characteristic
# equations from your paper (eqs. 32, 33, 34).
#
# X^2 + Y^2 = V^2,  X in (0, V)
# beta = sqrt(k1^2 - (X/a)^2)

import numpy as np
import math
import cmath

from scipy.special import jv, jvp, kv  # we will hand-code K' from kv
from scipy.optimize import brentq


def Kprime(n, x):
    """
    Derivative of K_n(x) w.r.t. x.
    Using identity: d/dx K_n(x) = -K_{n+1}(x) + n/x K_n(x)
    """
    if x == 0:
        # strictly speaking K_n diverges at 0; but we will never call at x=0
        return np.nan
    return -kv(n+1, x) + (n/x)*kv(n, x)


class StepIndexFiberDispersion:
    """
    Container for fiber parameters and dispersion-equation solvers
    for TE/TM/HE/EH modes under WGA.

    Parameters
    ----------
    ld     : float
        Wavelength [m]
    a      : float
        Core radius [m]
    n_core : float
        Core refractive index n1
    n_clad : float
        Cladding index n2
    """

    def __init__(self, ld=633e-9, a=25e-6, n_core=1.45, n_clad=1.44):
        self.ld = ld
        self.a = a
        self.n1 = n_core
        self.n2 = n_clad

        self.k0 = 2.0*math.pi / ld
        self.k1 = self.k0 * n_core
        self.k2 = self.k0 * n_clad

        # Normalized frequency V
        self.V = self.k0 * a * math.sqrt(n_core**2 - n_clad**2)

    # ------------------------------------------------------------------
    #  helpers: J'/ (X J), K'/ (Y K)
    # ------------------------------------------------------------------
    def _J_over_XJ(self, n, X):
        Jn = jv(n, X)
        if Jn == 0:
            return np.inf
        Jn_p = jvp(n, X, 1)
        return Jn_p / (X * Jn)

    def _K_over_YK(self, n, Y):
        Kn = kv(n, Y)
        if Kn == 0:
            return np.inf
        Kn_p = Kprime(n, Y)
        return Kn_p / (Y * Kn)

    # ------------------------------------------------------------------
    #  Dispersion equations f(X) = 0
    # ------------------------------------------------------------------

    def f_TE0(self, X):
        """
        TE_0n:  J0'(X)/(X J0(X)) + K0'(Y)/(Y K0(Y)) = 0
        where Y = sqrt(V^2 - X^2)
        """
        if X <= 0 or X >= self.V:
            return np.nan

        Y = math.sqrt(self.V**2 - X**2)
        lhs = self._J_over_XJ(0, X)
        rhs = self._K_over_YK(0, Y)
        return lhs + rhs

    def f_TM0(self, X):
        """
        TM_0n: (n1^2 / n2^2) J0'(X)/(X J0(X)) + K0'(Y)/(Y K0(Y)) = 0
        """
        if X <= 0 or X >= self.V:
            return np.nan

        Y = math.sqrt(self.V**2 - X**2)
        lhs = (self.n1**2 / self.n2**2) * self._J_over_XJ(0, X)
        rhs = self._K_over_YK(0, Y)
        return lhs + rhs

    def f_HE_EH(self, X, m_azim, family):
        """
        HE/EH for m >= 1 under WGA, eq. (34):

            J_m'(X)/(X J_m(X)) + K_m'(Y)/(Y K_m(Y))
            - s * m (1/X^2 + 1/Y^2) = 0

        where s = -1 for HE (use "-m"), s = +1 for EH (use "+m").
        """
        if X <= 0 or X >= self.V:
            return np.nan

        Y = math.sqrt(self.V**2 - X**2)

        if m_azim < 1:
            raise ValueError("HE/EH require m >= 1 (azimuthal index).")

        family = family.upper()
        if family == "HE":
            s = -1.0
        elif family == "EH":
            s = +1.0
        else:
            raise ValueError("family must be 'HE' or 'EH'.")

        term_J = self._J_over_XJ(m_azim, X)
        term_K = self._K_over_YK(m_azim, Y)
        corr   = s * m_azim * (1.0/X**2 + 1.0/Y**2)

        return term_J + term_K - corr

    # ------------------------------------------------------------------
    #  Root finding on X in (0, V)
    # ------------------------------------------------------------------

    def _scan_roots(self, f, m_azim=None, family=None,
                    num_scan=4000, X_min_ratio=1e-4, X_max_ratio=0.999):
        """
        Generic 1D scan to find sign changes of f(X), then refine by brentq.
        Returns a sorted list of roots in (0, V).
        """
        X_min = self.V * X_min_ratio
        X_max = self.V * X_max_ratio

        Xs = np.linspace(X_min, X_max, num_scan)
        fvals = []

        for X in Xs:
            if family is None:
                # TE/TM
                val = f(X)
            else:
                # HE/EH
                val = f(X, m_azim, family)
            fvals.append(val)

        fvals = np.array(fvals, dtype=float)
        roots = []

        for i in range(len(Xs)-1):
            f1, f2 = fvals[i], fvals[i+1]
            if not np.isfinite(f1) or not np.isfinite(f2):
                continue
            if f1 == 0.0:
                roots.append(Xs[i])
            elif f1 * f2 < 0.0:
                # sign change, refine with brentq
                try:
                    if family is None:
                        root = brentq(f, Xs[i], Xs[i+1])
                    else:
                        root = brentq(lambda x: f(x, m_azim, family),
                                      Xs[i], Xs[i+1])
                    roots.append(root)
                except ValueError:
                    pass

        roots = sorted(roots)
        return roots

    # ------------------------------------------------------------------
    #  Public API: solve for (X_mn, beta_mn)
    # ------------------------------------------------------------------

    def solve_mode(self, family, m_azim, n_radial):
        """
        Solve dispersion equation and return (X_mn, beta_mn).

        family  : 'TE', 'TM', 'HE', 'EH'
        m_azim  : azimuthal index m (0,1,2,...)
        n_radial: radial index n (1,2,3,...) -> which intersection (root)

        For TE/TM, only m_azim=0 is meaningful in this simplified form.
        For HE/EH, require m_azim>=1.
        """
        fam = family.upper()

        if fam == "TE":
            if m_azim != 0:
                raise ValueError("This TE dispersion is for m=0 only.")
            roots = self._scan_roots(self.f_TE0)
        elif fam == "TM":
            if m_azim != 0:
                raise ValueError("This TM dispersion is for m=0 only.")
            roots = self._scan_roots(self.f_TM0)
        elif fam in ("HE", "EH"):
            if m_azim < 1:
                raise ValueError("HE/EH modes require m>=1.")
            roots = self._scan_roots(self.f_HE_EH,
                                     m_azim=m_azim,
                                     family=fam)
        else:
            raise ValueError("family must be 'TE','TM','HE','EH'.")

        if len(roots) < n_radial:
            raise RuntimeError(
                f"Not enough roots for {family}{m_azim}: "
                f"wanted n={n_radial}, found {len(roots)}."
            )

        X_mn = roots[n_radial - 1]

        # back out beta
        term = self.k1**2 - (X_mn / self.a)**2
        if term >= 0:
            beta_mn = math.sqrt(term)
        else:
            beta_mn = cmath.sqrt(term)  # evanescent

        return X_mn, beta_mn
