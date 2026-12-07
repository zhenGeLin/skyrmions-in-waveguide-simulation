# DielectricWaveguide.py
# parallel to your Waveguide.py, but for weakly guiding cylindrical dielectric fiber
# uses Snitzer-like formulas for HE/EH/TE/TM transverse fields
# and provides get_Es(...) compatible with SkyPy.SkyDensity

import numpy as np
import math, cmath
from scipy.special import jv, jn_zeros, kv

# small helper: cart <-> polar
def cart2polar(x, y):
    r = math.hypot(x, y)
    if r == 0:
        return 0.0, 0.0
    th = math.atan2(y, x)
    return r, th

class dielectric_waveguide:
    """
    base class: stores geometry + materials,
    and provides helper to get V, u, w, beta
    """
    def __init__(self, ld=633e-9, a=25e-6, n_core=1.45, n_clad=1.44):
        self.ld = ld
        self.k0 = 2*math.pi/ld
        self.a = a
        self.n_core = n_core
        self.n_clad = n_clad
        self.V = self.k0 * a * math.sqrt(n_core**2 - n_clad**2)

    # --- weak-guiding "guess" of transverse root u, like Snitzer's two families
    def guess_u(self, kind, n, m):
        kind = kind.upper()
        if kind == "HE":
            order = max(n-1, 0)
            return jn_zeros(order, m)[-1]
        elif kind == "EH":
            order = n+1
            return jn_zeros(order, m)[-1]
        elif kind == "TM":
            return jn_zeros(0, m)[-1]
        elif kind == "TE":
            return jn_zeros(1, m)[-1]
        else:
            raise ValueError(f"unknown dielectric mode kind {kind}")

    def get_beta_from_u(self, u):
        tmp = (self.n_core*self.k0)**2 - (u/self.a)**2
        if tmp >= 0:
            return math.sqrt(tmp)
        else:
            return cmath.sqrt(tmp)

    def get_w_from_u(self, u):
        tmp = self.V**2 - u**2
        return math.sqrt(tmp) if tmp > 0 else 0.0


class dmode(dielectric_waveguide):
    """
    actual mode object, like your Waveguide.wgmode
    must provide:
      - Ex(r,theta)
      - Ey(r,theta)
      - get_Es(r,theta) -> (Ex,Ey,dEdx,dEdy) with shapes (complex), (complex), (2,1), (2,1)
    """
    def __init__(self,
                 ld=633e-9,
                 a=25e-6,
                 n_core=1.45,
                 n_clad=1.44,
                 kind="HE",
                 n=1,
                 m=1,
                 mode_id=None):
        super().__init__(ld=ld, a=a, n_core=n_core, n_clad=n_clad)
        self.kind = kind.upper()
        self.n = n
        self.m = m

        # transverse parameters
        self.u = self.guess_u(self.kind, self.n, self.m)
        self.w = self.get_w_from_u(self.u)

        # propagation constant
        self.beta = self.get_beta_from_u(self.u)

        # id for superposition dict
        if mode_id is None:
            self.id = f"{self.kind}_{self.n}_{self.m}"
        else:
            self.id = mode_id

    # --------- core transverse field (weak-guiding Snitzer-style)
    def _core_cyl_field(self, r, theta, z=0.0):
        """
        return (Er, Etheta) in cylindrical coordinates, r<=a
        """
        if r < 1e-15:
            r = 1e-15

        x = self.u * r / self.a
        kind = self.kind
        n = self.n

        if kind in ("HE", "EH"):
            if kind == "HE":
                order = max(n-1, 0)
                sign = -1.0
            else:
                order = n+1
                sign = +1.0
            J = jv(order, x)
            Er = sign * J * math.cos(n*theta)
            Etheta = J * math.sin(n*theta)

        elif kind == "TM" and n == 0:
            J1 = jv(1, x)
            Er = J1
            Etheta = 0.0

        elif kind == "TE" and n == 0:
            J1 = jv(1, x)
            Er = 0.0
            Etheta = J1

        else:
            # fallback: treat like HE
            order = max(n-1, 0)
            J = jv(order, x)
            Er = -J * math.cos(n*theta)
            Etheta = J * math.sin(n*theta)

        phase = cmath.exp(1j * self.beta * z)
        return Er*phase, Etheta*phase

    # --------- cladding transverse field (decaying)
    def _clad_cyl_field(self, r, theta, z=0.0):
        kind = self.kind
        n = self.n
        if self.w == 0:
            return 0.0+0j, 0.0+0j

        if kind in ("HE", "EH"):
            if kind == "HE":
                order = max(n-1, 0)
                sign = -1.0
            else:
                order = n+1
                sign = +1.0
            rho = self.w * r / self.a
            K = kv(order, rho)
            Er = sign * K * math.cos(n*theta)
            Etheta = K * math.sin(n*theta)
        else:
            rho = self.w * r / self.a
            K1 = kv(1, rho)
            if kind == "TM":
                Er = K1
                Etheta = 0.0
            else:
                Er = 0.0
                Etheta = K1

        phase = cmath.exp(1j * self.beta * z)
        return Er*phase, Etheta*phase

    # --------- convert to cartesian
    def Ex(self, r, theta, z=0.0):
        if r <= self.a:
            Er, Eth = self._core_cyl_field(r, theta, z)
        else:
            Er, Eth = self._clad_cyl_field(r, theta, z)
        c = math.cos(theta)
        s = math.sin(theta)
        return c*Er - s*Eth

    def Ey(self, r, theta, z=0.0):
        if r <= self.a:
            Er, Eth = self._core_cyl_field(r, theta, z)
        else:
            Er, Eth = self._clad_cyl_field(r, theta, z)
        c = math.cos(theta)
        s = math.sin(theta)
        return s*Er + c*Eth

    # --------- fully compatible with SkyPy: return Ex,Ey,dEdx,dEdy
    def get_Es(self, r, theta, z=0.0):
        """
        emulate Waveguide.wgmode.get_Es:
        return (Ex, Ey, dEdx, dEdy)
        where dEdx, dEdy are 2x1 column vectors
        """
        # field at (r,theta)
        Ex0 = self.Ex(r, theta, z)
        Ey0 = self.Ey(r, theta, z)

        # finite-difference step in Cartesian
        h = 1e-4 * self.a

        # current Cartesian
        x0 = r * math.cos(theta)
        y0 = r * math.sin(theta)

        # sample at x+h, x-h
        xph, yph = x0 + h, y0
        xmh, ymh = x0 - h, y0
        r_ph, th_ph = cart2polar(xph, yph)
        r_mh, th_mh = cart2polar(xmh, ymh)
        Ex_xph = self.Ex(r_ph, th_ph, z); Ey_xph = self.Ey(r_ph, th_ph, z)
        Ex_xmh = self.Ex(r_mh, th_mh, z); Ey_xmh = self.Ey(r_mh, th_mh, z)

        dExdx = (Ex_xph - Ex_xmh) / (2*h)
        dEydx = (Ey_xph - Ey_xmh) / (2*h)

        # sample at y+h, y-h
        xpv, ypv = x0, y0 + h
        xmv, ymv = x0, y0 - h
        r_pv, th_pv = cart2polar(xpv, ypv)
        r_mv, th_mv = cart2polar(xmv, ymv)
        Ex_ypv = self.Ex(r_pv, th_pv, z); Ey_ypv = self.Ey(r_pv, th_pv, z)
        Ex_ymv = self.Ex(r_mv, th_mv, z); Ey_ymv = self.Ey(r_mv, th_mv, z)

        dExdy = (Ex_ypv - Ex_ymv) / (2*h)
        dEydy = (Ey_ypv - Ey_ymv) / (2*h)

        # pack to column vectors like in Waveguide.py / SkyPy
        dEdx = np.array([[dExdx],[dEydx]], dtype=complex)
        dEdy = np.array([[dExdy],[dEydy]], dtype=complex)

        return Ex0, Ey0, dEdx, dEdy
