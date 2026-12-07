# DielectricWaveguideMethods.py
#
# helpers for:
# 1) superposition of dielectric modes (from DielectricWaveguide.py)
# 2) making SkyPy / SkyPlotNew compatible callables
# 3) sampling and plotting boundary/singularity curves on Poincaré sphere
#
# NOTE:
#   - All the "physics realism" (dispersion, exact transverse fields) is now
#     inside DielectricWaveguide.dmode. This file treats each mode as a black
#     box that can provide Ex,Ey and their derivatives via get_Es(...).

import numpy as np
import math
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # needed for 3D plotting

import SkyPy
import SkyPlotNew
import SkyGen

from DielectricWaveguide import dmode 
import os, datetime


def save_poincare_curves(boundary, singularity, outdir="data/diel"):
    os.makedirs(outdir, exist_ok=True)
    ts = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    np.save(os.path.join(outdir, f"{ts}-boundary.npy"), boundary)
    np.save(os.path.join(outdir, f"{ts}-singularity.npy"), singularity)
    print("saved to", outdir)


# -------------------------------------------------
# 0. superpose Jones at (r,theta,z)
# -------------------------------------------------
def superposed_jones(modes, coeffs, r, theta, z=0.0):
    """
    modes  : list of dmode objects
    coeffs : dict {mode.id: complex}
    return Jones vector [[Ex],[Ey]]
    """
    Ex_tot = 0+0j
    Ey_tot = 0+0j
    for md in modes:
        c = coeffs.get(md.id, 0.0+0j)
        Ex, Ey, _, _ = md.get_Es(r, theta, z)
        Ex_tot += c * Ex
        Ey_tot += c * Ey
    return np.array([[Ex_tot],[Ey_tot]], dtype=complex)


# -------------------------------------------------
# 1. make Poincaré map for SkyPlotNew
# -------------------------------------------------
def make_poincare_map(modes, coeffs, z=0.0):
    """
    returns f(r,theta) -> 3x1 Stokes (on Poincaré)
    good for SkyPlotNew.plotHuePolar(...)
    """
    def f(r, theta):
        E = superposed_jones(modes, coeffs, r, theta, z)
        return SkyPy.jones2poincare(E)
    return f


def show_polar_poincare(modes, coeffs, z=0.0,
                        rmax=None, num=120,
                        mark_singularity=True,
                        Nr_sing=128, Nth_sing=256,
                        eps_rel_sing=1e-3):
    """
    quick polar polarization map + (可选)singularity 标记

    mark_singularity=True 时，会在图上用小点标出
    |E| < eps_rel_sing * max(|E|) 的点。
    """
    if rmax is None:
        rmax = modes[0].a
    f = make_poincare_map(modes, coeffs, z)

    fig, ax = plt.subplots(subplot_kw={'projection': 'polar'})
    SkyPlotNew.plotHuePolar(ax, f, num=num, rmax=rmax)

    if mark_singularity:
        r_sing, th_sing = find_singularity_points(
            modes, coeffs, z=z, a=rmax,
            Nr=Nr_sing, Nth=Nth_sing,
            eps_rel=eps_rel_sing
        )
        if len(r_sing) > 0:
            # matplotlib 极坐标是 (theta, r)
            ax.scatter(th_sing, r_sing,
                       s=10,
                       c="white",
                       edgecolors="black",
                       linewidths=0.5,
                       zorder=5,
                       label="singularity")
            ax.legend(loc="upper right", fontsize=8)

    plt.show()


# -------------------------------------------------
# 2. generalized-skyrmion-ready density callable
#    (to plug into your old processSkyN)
# -------------------------------------------------
def make_SkyDensity_callable(modes, coeffs, z=0.0):
    """
    return SkyD(r,theta) that gives r * local_sky_density
    same style as your current metallic code
    """
    def SkyD(r, theta):
        Ex_tot = 0+0j
        Ey_tot = 0+0j
        dExdx_tot = 0+0j
        dEydx_tot = 0+0j
        dExdy_tot = 0+0j
        dEydy_tot = 0+0j
        for md in modes:
            c = coeffs.get(md.id, 0.0+0j)
            Ex, Ey, dEdx, dEdy = md.get_Es(r, theta, z)
            Ex_tot    += c * Ex
            Ey_tot    += c * Ey
            dExdx_tot += c * dEdx[0,0]
            dEydx_tot += c * dEdx[1,0]
            dExdy_tot += c * dEdy[0,0]
            dEydy_tot += c * dEdy[1,0]

        E_vec   = np.array([[Ex_tot],[Ey_tot]], dtype=complex)
        dEdx_v  = np.array([[dExdx_tot],[dEydx_tot]], dtype=complex)
        dEdy_v  = np.array([[dExdy_tot],[dEydy_tot]], dtype=complex)

        dens = SkyPy.SkyDensity(E_vec, dEdx_v, dEdy_v)
        return r * dens
    return SkyD


# =================================================
# 3. Poincaré splitting curves
#     (boundary loop + singularity loop)
# =================================================

def _jones_to_stokes_unit(Ex, Ey):
    """return (s1,s2,s3) normalized, safe for plotting on sphere"""
    S0 = np.abs(Ex)**2 + np.abs(Ey)**2
    S1 = np.abs(Ex)**2 - np.abs(Ey)**2
    S2 = 2 * np.real(Ex * np.conj(Ey))
    S3 = -2 * np.imag(Ex * np.conj(Ey))
    if S0 == 0:
        return 0.0, 0.0, 0.0
    return S1/S0, S2/S0, S3/S0


def sample_poincare_boundary_loop(modes, coeffs,
                                  z=0.0,
                                  a=None,
                                  r_factor=1.0,
                                  num_phi=360,
                                  report_S3=False):
    """
    在 r = r_factor * a 上转一圈，采样到 Poincaré 上的一条闭合曲线
    r_factor=1.0 对应原来的 boundary (r=a)，
    r_factor=0.5 就是在 r = 0.5a 上的 loop。

    return arrays (S1, S2, S3)
    """
    if a is None:
        a = modes[0].a

    r_sample = r_factor * a

    phis = np.linspace(0.0, 2*np.pi, num_phi, endpoint=False)
    S1, S2, S3 = [], [], []
    max_abs_S3 = 0.0

    for phi in phis:
        Ex_tot = 0+0j
        Ey_tot = 0+0j
        for md in modes:
            c = coeffs.get(md.id, 0.0+0j)
            Ex, Ey, _, _ = md.get_Es(r_sample, phi, z)
            Ex_tot += c * Ex
            Ey_tot += c * Ey
        s1, s2, s3 = _jones_to_stokes_unit(Ex_tot, Ey_tot)
        S1.append(s1); S2.append(s2); S3.append(s3)
        if abs(s3) > max_abs_S3:
            max_abs_S3 = abs(s3)

    if report_S3:
        print(f"[sample_poincare_boundary_loop] r = {r_sample/a:.3f}a, "
              f"max|S3| = {max_abs_S3:.3f}")

    return np.array(S1), np.array(S2), np.array(S3)



def sample_poincare_singularity_loop(modes, coeffs, z=0.0,
                                     a=None,
                                     Nr=128, Nth=256,
                                     eps_rel=1e-3,
                                     offset_factor=1.5):
    """
    扫整个截面，找到 |E| < eps_rel * max(|E|) 的点，把它们当作singularity，
    然后往外挪 offset，再映射到 Poincaré 上。
    return arrays (S1, S2, S3) —— 可能是散点，不一定顺序连成环
    """
    if a is None:
        a = modes[0].a

    r_vals  = np.linspace(0.0, a, Nr)
    th_vals = np.linspace(0.0, 2*np.pi, Nth, endpoint=False)

    Et = np.zeros((Nr, Nth))
    for i, r in enumerate(r_vals):
        for j, th in enumerate(th_vals):
            Ex_tot = 0+0j
            Ey_tot = 0+0j
            for md in modes:
                c = coeffs.get(md.id, 0.0+0j)
                Ex, Ey, _, _ = md.get_Es(r, th, z)
                Ex_tot += c * Ex
                Ey_tot += c * Ey
            Et[i,j] = math.sqrt((np.abs(Ex_tot)**2 + np.abs(Ey_tot)**2))

    max_et = np.max(Et)
    if max_et == 0:
        return np.array([]), np.array([]), np.array([])

    tol = eps_rel * max_et

    S1_list, S2_list, S3_list = [], [], []

    dr = a / (Nr - 1)
    eps_edge = 1e-3 * a

    for i, r in enumerate(r_vals):
        for j, th in enumerate(th_vals):
            if Et[i, j] < tol:
                r_out = r + offset_factor * dr
                if r_out > a - eps_edge:
                    r_out = a - eps_edge

                Ex_tot = 0+0j
                Ey_tot = 0+0j
                for md in modes:
                    c = coeffs.get(md.id, 0.0+0j)
                    Ex, Ey, _, _ = md.get_Es(r_out, th, z)
                    Ex_tot += c * Ex
                    Ey_tot += c * Ey

                s1, s2, s3 = _jones_to_stokes_unit(Ex_tot, Ey_tot)
                S1_list.append(s1); S2_list.append(s2); S3_list.append(s3)

    return np.array(S1_list), np.array(S2_list), np.array(S3_list)


def plot_poincare_curves(boundary_curve, singularity_curve=None,
                         ax=None, show=True, title=None):
    S1b, S2b, S3b = boundary_curve

    if ax is None:
        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')

    # 画一个淡灰色的球面
    u = np.linspace(0, 2*np.pi, 80)
    v = np.linspace(0, np.pi, 40)
    xs = np.outer(np.cos(u), np.sin(v))
    ys = np.outer(np.sin(u), np.sin(v))
    zs = np.outer(np.ones_like(u), np.cos(v))
    ax.plot_surface(xs, ys, zs,
                    rstride=4, cstride=4,
                    color='lightgray', alpha=0.15, linewidth=0)

    # 边界曲线
    ax.plot(S1b, S2b, S3b, color='blue', linewidth=2, label='boundary')

    # 奇点曲线/散点
    if singularity_curve is not None:
        S1s, S2s, S3s = singularity_curve
        if len(S1s) > 0:
            ax.scatter(S1s, S2s, S3s,
                       color='red', s=15, alpha=0.9, label='singularity')

    ax.set_xlabel('S1'); ax.set_ylabel('S2'); ax.set_zlabel('S3')
    ax.set_xlim([-1,1]); ax.set_ylim([-1,1]); ax.set_zlim([-1,1])
    ax.set_box_aspect([1,1,1])
    if title:
        ax.set_title(title)
    ax.legend()
    if show:
        plt.show()
    return ax

def find_singularity_points(modes, coeffs, z=0.0,
                            a=None,
                            Nr=128, Nth=256,
                            eps_rel=1e-3):
    """
    在横截面上扫一遍，找到 |E| < eps_rel * max(|E|) 的点，
    返回这些点的 (r_list, theta_list)，用于在极坐标图上打点。

    参数设置尽量和 sample_poincare_singularity_loop 保持一致。
    """
    if a is None:
        a = modes[0].a

    r_vals  = np.linspace(0.0, a, Nr)
    th_vals = np.linspace(0.0, 2*np.pi, Nth, endpoint=False)

    Et = np.zeros((Nr, Nth))
    for i, r in enumerate(r_vals):
        for j, th in enumerate(th_vals):
            Ex_tot = 0+0j
            Ey_tot = 0+0j
            for md in modes:
                c = coeffs.get(md.id, 0.0+0j)
                Ex, Ey, _, _ = md.get_Es(r, th, z)
                Ex_tot += c * Ex
                Ey_tot += c * Ey
            Et[i,j] = math.sqrt((np.abs(Ex_tot)**2 + np.abs(Ey_tot)**2))

    max_et = np.max(Et)
    if max_et == 0:
        return np.array([]), np.array([])

    tol = eps_rel * max_et

    r_list  = []
    th_list = []
    for i, r in enumerate(r_vals):
        for j, th in enumerate(th_vals):
            if Et[i,j] < tol:
                r_list.append(r)
                th_list.append(th)

    return np.array(r_list), np.array(th_list)



# -------------------------------------------------
# 4. demo
# -------------------------------------------------
if __name__ == "__main__":
    # 几个测试模式（这里 A,B,C,D 用 dmode 的默认值，
    # 真正的物理解之后，你会在构造 dmode 时显式传入）
    a = 25e-6
    n_core = 1.46
    n_clad = 1.44
    ld = 633e-9

    he11 = dmode(ld=ld, a=a, n_core=n_core, n_clad=n_clad, kind="HE", n=1, m=1)
    eh11 = dmode(ld=ld, a=a, n_core=n_core, n_clad=n_clad, kind="EH", n=1, m=1)
    he21 = dmode(ld=ld, a=a, n_core=n_core, n_clad=n_clad, kind="HE", n=2, m=1)
    he31 = dmode(ld=ld, a=a, n_core=n_core, n_clad=n_clad, kind="HE", n=3, m=1)

    te01 = dmode(ld=ld, a=a, n_core=n_core, n_clad=n_clad, kind="TE", n=0, m=1)

    modes = [he21]
    coeffs = {
        #he21.id: 1+0j,
        he21.id: 1+0j,
        #he11.id: 1+0j,
        #eh11.id: 0+1j,
        #te01.id:1+0j,
    }

    show_polar_poincare(modes, coeffs, z=0.0,
                    rmax=a,
                    mark_singularity=True)

    # 2. 用相同 eps_rel_sing 参数生成 Poincaré 上的 singularity loop
    #bcurve = sample_poincare_boundary_loop(modes, coeffs, z=0.0, a=a)
    #scurve = sample_poincare_singularity_loop(modes, coeffs, z=0.0, a=a,eps_rel=1e-3)
    #plot_poincare_curves(bcurve, scurve)
        # r = a 的 loop（原来的）
    # bcurve = sample_poincare_boundary_loop(modes, coeffs, z=0.0, a=a)

    # r = 0.5 a 的 Poincaré loop
    bcurve = sample_poincare_boundary_loop(
        modes, coeffs,
        z=0.0,
        a=a,
        r_factor=0.5,
        report_S3=True
    )

    scurve = sample_poincare_singularity_loop(
        modes, coeffs, z=0.0, a=a, eps_rel=1e-3
    )

    plot_poincare_curves(bcurve, scurve,
                         title="Poincaré loop at r = 0.5 a")
