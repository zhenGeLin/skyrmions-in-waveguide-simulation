# DielectricWaveguide.py
# Step-index cylindrical dielectric fiber with TE / TM / HE / EH dispersion
# and SkyPy-compatible get_Es(...)
#
# NOTE:
#   - This version simulate a true
#     numerical solution of the dispersion equations from
#     "Cylindrical Fiber Mode Solution Derivation".
#   - A_over_B is left as an input hook so that an external module can
#     supply the exact Ez/Hz ratio from the boundary-condition algebra.
#
# Name:Zhenglin Li
# Contact:zhenglin.li@mansfield.ox.ac.uk
# Organization: Vectorial Optics and Photonics Group

import numpy as np
import math, cmath

# SciPy is needed for Bessel functions
try:
    from scipy.special import jv, jvp, kv, kvp
except ImportError as e:
    raise ImportError(
        "DielectricWaveguide.py requires scipy.special "
        "(jv, jvp, kv, kvp). Please install SciPy."
    ) from e

#physical settings
c0   = 299792458.0
mu0  = 4e-7 * math.pi
eps0 = 1.0 / (mu0 * c0 * c0)


# ---------- small helper: cart <-> polar ----------
def cart2polar(x, y):
    r = math.hypot(x, y)
    if r == 0:
        return 0.0, 0.0
    th = math.atan2(y, x)
    return r, th


def polar2cart(r, th):
    return r * math.cos(th), r * math.sin(th)


# =========================================================
# Base fiber class: geometry + dispersion solver
# =========================================================
class dielectric_waveguide:
    """
    Base class: stores geometry/materials and provides
    dispersion solver for TE/TM/HE/EH modes.

    Conventions:
      - ld      : vacuum wavelength
      - a       : core radius
      - n_core  : n1
      - n_clad  : n2
      - V       : k0 * a * sqrt(n1^2 - n2^2)  (dimensionless)
      - X       : k_t * a
      - Y       : alpha * a, with Y^2 = V^2 - X^2
    """

    def __init__(self, ld=633e-9, a=25e-6, n_core=1.45, n_clad=1.44):
        self.ld = ld
        self.k0 = 2 * math.pi / ld
        self.a = a
        self.n_core = n_core
        self.n_clad = n_clad
        if n_core <= n_clad:
            raise ValueError("Require n_core > n_clad for guided modes.")
        self.V = self.k0 * a * math.sqrt(n_core**2 - n_clad**2)

    # ---------- helpers for beta, w ----------
    #get beta through X
    def beta_from_X(self, X):
        """
        beta from X = k_t * a:
            beta^2 = (n_core*k0)^2 - (X/a)^2
        """
        tmp = (self.n_core * self.k0) ** 2 - (X / self.a) ** 2
        if tmp >= 0:
            return math.sqrt(tmp)
        else:
            return cmath.sqrt(tmp)

    def get_w_from_u(self, u):
        """
        w from u=X:
            Y^2 = V^2 - X^2  (dimensionless)
        """
        tmp = self.V**2 - u**2
        return math.sqrt(tmp) if tmp > 0 else 0.0

    # =====================================================
    #   Dispersion relations
    # =====================================================

    #X and Y are connected
    def _XY_from_X(self, X):
        """
        Given X in (0, V), return (X, Y) with Y>0.
        """
        if X <= 0 or X >= self.V:
            return None, None
        Y2 = self.V**2 - X**2
        if Y2 <= 0:
            return None, None
        Y = math.sqrt(Y2)
        return X, Y

    def _bessel_ratios(self, m, X, Y):
        """
        Compute:
            Jm'(X)/(X Jm(X)), Km'(Y)/(Y Km(Y))
        """
        Jm = jv(m, X)
        Km = kv(m, Y)
        if abs(Jm) == 0 or abs(Km) == 0:
            return None, None

        Jm_p = jvp(m, X, 1)
        Km_p = kvp(m, Y, 1)

        J_ratio = Jm_p / (X * Jm)
        K_ratio = Km_p / (Y * Km)
        return J_ratio, K_ratio

    # ---- TE / TM (m=0) exact dispersion relation ----
    def _disp_TE(self, X):
        """
        TE_0m dispersion:
            J0'(X)/(X J0(X)) + K0'(Y)/(Y K0(Y)) = 0
        """
        X, Y = self._XY_from_X(X)
        if X is None:
            return np.nan
        J_ratio, K_ratio = self._bessel_ratios(0, X, Y)
        if J_ratio is None:
            return np.nan
        return J_ratio + K_ratio

    def _disp_TM(self, X):
        """
        TM_0m dispersion:
            (n1^2 / n2^2) J0'(X)/(X J0(X)) + K0'(Y)/(Y K0(Y)) = 0
        """
        X, Y = self._XY_from_X(X)
        if X is None:
            return np.nan
        J_ratio, K_ratio = self._bessel_ratios(0, X, Y)
        if J_ratio is None:
            return np.nan
        factor = (self.n_core**2) / (self.n_clad**2)
        return factor * J_ratio + K_ratio

    # ---- HE / EH (m>=1) weak-guiding dispersion ----
    def _disp_hybrid(self, kind, n_az, X):
        """
        Hybrid mode dispersion (weakly guiding, m >= 1):

        dispersion relation:
            Jm'(X)/(X Jm(X)) ≈ - K m'(Y)/(Y Km(Y)) ± m (1/X^2 + 1/Y^2)

        Rearranged to f(X)=0:
            HE : J_ratio + K_ratio + m*(1/X^2 + 1/Y^2) = 0
            EH : J_ratio + K_ratio - m*(1/X^2 + 1/Y^2) = 0

        Here n_az is the azimuthal index 'm' in common sense(we use n instead beacuse intiial wrong use(crying)).
        """
        X, Y = self._XY_from_X(X)
        if X is None:
            return np.nan
        m = int(n_az)
        if m <= 0:
            return np.nan

        J_ratio, K_ratio = self._bessel_ratios(m, X, Y)
        if J_ratio is None:
            return np.nan

        base = J_ratio + K_ratio
        delta = m * (1.0 / (X**2) + 1.0 / (Y**2))
        kind = kind.upper()
        if kind == "HE":
            return base + delta
        elif kind == "EH":
            return base - delta
        else:
            return np.nan

    # =====================================================
    #   Generic 1D root-finding on (0, V)
    # =====================================================

    def _find_roots_1d(self, f, num_roots, X_min=1e-6, num_samples=20000):
        """
        Very basic root-finder:
          - sample f on (X_min, V - eps)
          - detect sign changes
          - refine each sign change bracket with bisection

        Returns an ordered list of roots in (0, V).
        """
        # number_sample decides the precision
        V = self.V
        X_max = V * (1.0 - 1e-6)
        xs = np.linspace(X_min, X_max, num_samples)
        fs = np.array([f(x) for x in xs], dtype=complex)

        roots = []
        # Use only real part for sign; imaginary part is usually 0; Assume V>=X
        fs_real = np.real(fs)

        prev_x = xs[0]
        prev_f = fs_real[0]

        for x, fx in zip(xs[1:], fs_real[1:]):
            if np.isnan(fx) or np.isnan(prev_f) or np.isinf(fx) or np.isinf(prev_f):
                prev_x, prev_f = x, fx
                continue

            # Direct hit
            if fx == 0.0:
                roots.append(x)
            elif prev_f == 0.0:
                roots.append(prev_x)
            # Sign change
            elif fx * prev_f < 0.0:
                a, b = prev_x, x
                fa, fb = prev_f, fx
                # bisection
                for _ in range(60):
                    mid = 0.5 * (a + b)
                    fm = np.real(f(mid))
                    if np.isnan(fm) or np.isinf(fm):
                        break
                    if abs(fm) < 1e-10:
                        a = b = mid
                        break
                    if fa * fm < 0.0:
                        b, fb = mid, fm
                    else:
                        a, fa = mid, fm
                root = 0.5 * (a + b)
                roots.append(root)

            prev_x, prev_f = x, fx
            if len(roots) >= num_roots:
                break

        roots = sorted(roots)
        # Deduplicate close roots
        uniq_roots = []
        for r in roots:
            if not uniq_roots or abs(r - uniq_roots[-1]) > 1e-4:
                uniq_roots.append(r)
        return uniq_roots[:num_roots]

    # =====================================================
    #   Public: solve dispersion for (kind, n, m)
    # =====================================================

    #Most important function in this code
    def solve_X_beta(self, kind, n, m, use_snitzer_fallback=False):
        """
        Solve dispersion equation for a given mode (kind, n, m):

        Arguments:
          kind : "TE", "TM", "HE", "EH"
          n    : azimuthal index (fiber 'm' in the notes)
          m    : radial index (fiber 'l' in the notes)
        Returns:
          (X, beta)

        If use_snitzer_fallback = True and we fail to find enough roots,
        you can still call the old jn_zeros-based guess for debugging.
        """
        kind = kind.upper()
        n = int(n)
        m = int(m)
        if m <= 0:
            raise ValueError("radial index m must be >= 1")

        # TE/TM only exist for n=0 in the usual classification
        if kind in ("TE", "TM") and n != 0:
            raise ValueError("TE/TM modes require n=0 (m_phi = 0).")
        if kind in ("HE", "EH") and n <= 0:
            raise ValueError("HE/EH modes require n>=1.")

        if kind == "TE":
            f = self._disp_TE
        elif kind == "TM":
            f = self._disp_TM
        else:
            # HE / EH
            def f(X):
                return self._disp_hybrid(kind, n, X)

        roots = self._find_roots_1d(f, num_roots=m)

        # Check if the number of roots does not meet m(samller)
        if len(roots) < m:
            if use_snitzer_fallback:
                # fall back to the old Snitzer-style guess
                from scipy.special import jn_zeros

                if kind == "HE":
                    order = max(n - 1, 0)
                elif kind == "EH":
                    order = n + 1
                elif kind == "TM":
                    order = 0
                elif kind == "TE":
                    order = 1
                else:
                    raise ValueError(f"Unknown kind {kind}")
                roots = list(jn_zeros(order, m))
            else:
                raise RuntimeError(
                    f"Could not find {m} roots for {kind} n={n} with V={self.V:.3f}"
                )

        X = roots[m - 1]
        beta = self.beta_from_X(X)
        return X, beta
    # =====================================================
    #   public dispersion residual f(X) for debugging only(ignore it)
    # =====================================================

    def dispersion_residual(self, kind, n, X):
        """
        Wrapper exposing the SAME dispersion equations as solve_X_beta uses.
        This is ONLY for debugging / plotting.

        kind : "TE", "TM", "HE", "EH"
        n    : azimuthal index (ignored for TE/TM, used for HE/EH)
        X    : candidate k_t * a

        Returns: real(f(X)) where f(X)=0 is the dispersion equation.
        """
        kind = kind.upper()
        n = int(n)

        if kind == "TE":
            val = self._disp_TE(X)
        elif kind == "TM":
            val = self._disp_TM(X)
        elif kind in ("HE", "EH"):
            val = self._disp_hybrid(kind, n, X)
        else:
            raise ValueError(f"Unknown mode kind {kind}")

        # Only real part as well
        return float(np.real(val))



# =========================================================
# Mode object: u/beta from dispersion solver 
# =========================================================
class dmode(dielectric_waveguide):
    """
    Exact transverse plane cylindrical waveguide mode
    - kind: "TE", "TM", "HE", "EH"
    - n   : azimuthal index (m in common sense, we made it inverse here by mistake)
    - m   : radial index (which nth dispersion root)
    - A,B,C,D: Ez,Hz amplitude constant in core and cladding
        core:    Ez = A J_m(k_t r) cos(mφ) e^{-jβz}
                 Hz = B J_m(k_t r) sin(mφ) e^{-jβz}
        cladding:Ez = C K_m(α r)   cos(mφ) e^{-jβz}
                 Hz = D K_m(α r)   sin(mφ) e^{-jβz}
      (TE: A=C=0; TM: B=D=0; hybrid HE/EH: A,B,C,D non-zero normally，
       will be solved by another module Get_B_over_A based on the given beta)
    """

    def __init__(
        self,
        ld=633e-9,
        a=25e-6,
        n_core=1.45,
        n_clad=1.44,
        kind="HE",
        n=1,
        m=1,
        # can be set externally u=X or beta；or using diseprsion relation
        X=None,
        beta=None,
        # Exact modal coefficient
        A=None,
        B=None,
        C=None,
        D=None,
        mode_id=None,
    ):
        super().__init__(ld=ld, a=a, n_core=n_core, n_clad=n_clad)

        self.kind = kind.upper()
        self.n = int(n)  # azimuthal
        self.m = int(m)  # radial

        # ---- firstly get u(=X) and beta（set externally by input or using solve_X_beta） ----
        if X is not None and beta is not None:
            self.u = float(X)
            self.beta = beta
        elif X is not None:
            self.u = float(X)
            self.beta = self.beta_from_X(self.u)
        elif beta is not None:
            tmp = (self.n_core * self.k0) ** 2 - beta**2
            if tmp <= 0:
                raise ValueError("beta is out of guided range.")
            self.u = self.a * math.sqrt(tmp)
            self.beta = beta
        else:
            self.u, self.beta = self.solve_X_beta(self.kind, self.n, self.m)

        # 1D parameter w，and α = w/a
        self.w = self.get_w_from_u(self.u)

        # regional material parameters & ω
        self.mu1 = mu0
        self.mu2 = mu0
        self.eps1 = self.n_core**2 * eps0
        self.eps2 = self.n_clad**2 * eps0
        self.omega = c0 * self.k0

        # ---- mode amplitude constant：If not given externally, make it a test setting ----
        if A is None and B is None and C is None and D is None:
            if self.kind == "TE":
                # TE: Ez = 0, Hz ≠ 0
                A = 0.0
                B = 1.0
                C = 0.0
                D = 1.0
            elif self.kind == "TM":
                # TM: Hz = 0, Ez ≠ 0
                A = 1.0
                B = 0.0
                C = 1.0
                D = 0.0
            else:
                # hybird A=B=C=D=1，replaced by physical value later
                A =  C = D = 1.0
                B = -1j

        self.A = complex(0.0 if A is None else A)
        self.B = complex(0.0 if B is None else B)
        self.C = complex(0.0 if C is None else C)
        self.D = complex(0.0 if D is None else D)

        # mode id for superposition dict
        if mode_id is None:
            self.id = f"{self.kind}_{self.n}_{self.m}"
        else:
            self.id = mode_id

    # ------------------------------------------------------------------
    #  Exact core transverse field :Er_core, Eφ_core
    # ------------------------------------------------------------------
    def _core_cyl_field(self, r, theta, z=0.0):
        """
        Eφ = -j/k_t^2 ( -mβ/r A J_m(k_t r) sin(mφ) - ω μ1 B k_t J'_m(k_t r) sin(mφ) ) e^{-jβz}
        Er = -j/k_t^2 ( -mωμ1/r B J_m(k_t r) cos(mφ) + β k_t A J'_m(k_t r) cos(mφ) ) e^{-jβz}
        """
        if r < 1e-15:
            r = 1e-15

        m = self.n
        k_t = self.u / self.a
        k_t2 = k_t * k_t
        ρ = k_t * r

        Jm = jv(m, ρ)
        Jm_p = jvp(m, ρ, 1)

        A, B = self.A, self.B
        ω = self.omega
        μ1 = self.mu1

        phase = cmath.exp(-1j * self.beta * z)
        sinm = math.sin(m * theta)
        cosm = math.cos(m * theta)

        # Eφ_core
        Ephi = (
            -1j
            / k_t2
            * (
                -m * self.beta / r * A * Jm * sinm
                - ω * μ1 * B * k_t * Jm_p * sinm
            )
            * phase
        )

        # Er_core
        Er = (
            -1j
            / k_t2
            * (
                -m * ω * μ1 / r * B * Jm * cosm
                + self.beta * k_t * A * Jm_p * cosm
            )
            * phase
        )

        return Er, Ephi

    # ------------------------------------------------------------------
    #  Exact cladding transverse field Er_core, Eφ_core
    # ------------------------------------------------------------------
    def _clad_cyl_field(self, r, theta, z=0.0):
        """
        Eφ =  j/α^2 ( -mβ/r C K_m(α r) sin(mφ) - ω μ2 D α K'_m(α r) sin(mφ) ) e^{-jβz}
        Er =  j/α^2 ( ω μ2 [ m/r D K_m(α r) + β C α K'_m(α r) ] cos(mφ) ) e^{-jβz}
        """
        if r < 1e-15:
            r = 1e-15
        if self.w == 0:
            return 0.0 + 0j, 0.0 + 0j

        m = self.n
        α = self.w / self.a
        α2 = α * α
        ρ = α * r

        Km = kv(m, ρ)
        Km_p = kvp(m, ρ, 1)

        C, D = self.C, self.D
        ω = self.omega
        μ2 = self.mu2

        phase = cmath.exp(-1j * self.beta * z)
        sinm = math.sin(m * theta)
        cosm = math.cos(m * theta)

        # Eφ_clad
        Ephi = (
            1j
            / α2
            * (
                -m * self.beta / r * C * Km * sinm
                - ω * μ2 * D * α * Km_p * sinm
            )
            * phase
        )

        # Er_clad
        Er = (
            1j
            / α2
            * (
                ω * μ2 * (m / r * D * Km + self.beta * C * α * Km_p) * cosm
            )
            * phase
        )

        return Er, Ephi

    # ------------------------------------------------------------------
    #  Export：Ex, Ey, get_Es
    # ------------------------------------------------------------------
    def cyl_field(self, r, theta, z=0.0):
        if r <= self.a:
            return self._core_cyl_field(r, theta, z=z)
        else:
            return self._clad_cyl_field(r, theta, z=z)

    def Ex(self, r, theta, z=0.0):
        Er, Ephi = self.cyl_field(r, theta, z=z)
        return Er * math.cos(theta) - Ephi * math.sin(theta)

    def Ey(self, r, theta, z=0.0):
        Er, Ephi = self.cyl_field(r, theta, z=z)
        return Er * math.sin(theta) + Ephi * math.cos(theta)

    def get_Es(self, r, theta, z=0.0, h=None):
        """
        SkyPy：return (Ex0, Ey0, dEdx, dEdy)，
        """
        x0, y0 = polar2cart(r, theta)
        Ex0 = self.Ex(r, theta, z)
        Ey0 = self.Ey(r, theta, z)

        if h is None:
            h = 1e-3 * self.a

        def field_at(x, y):
            rr, th = cart2polar(x, y)
            return self.Ex(rr, th, z), self.Ey(rr, th, z)

        # x 向有限差分
        Ex_p, Ey_p = field_at(x0 + h, y0)
        Ex_m, Ey_m = field_at(x0 - h, y0)
        dExdx = (Ex_p - Ex_m) / (2 * h)
        dEydx = (Ey_p - Ey_m) / (2 * h)

        # y 向有限差分
        Ex_p, Ey_p = field_at(x0, y0 + h)
        Ex_m, Ey_m = field_at(x0, y0 - h)
        dExdy = (Ex_p - Ex_m) / (2 * h)
        dEydy = (Ey_p - Ey_m) / (2 * h)

        dEdx = np.array([[dExdx], [dEydx]], dtype=complex)
        dEdy = np.array([[dExdy], [dEydy]], dtype=complex)

        return Ex0, Ey0, dEdx, dEdy