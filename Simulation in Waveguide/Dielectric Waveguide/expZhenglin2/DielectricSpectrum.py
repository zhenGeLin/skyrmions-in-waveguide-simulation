# DielectricSpectrum.py
#
# Compute eigenvalues (X, beta, neff) of TE / TM / HE / EH modes
# for a given step-index cylindrical dielectric fiber,
# and plot the "dispersion-root" distribution.
#
# REQUIRE:
#   DielectricWaveguide.py with:
#       class dielectric_waveguide
#       method solve_X_beta(kind, n, m, ...)
#

import math
import numpy as np
import matplotlib.pyplot as plt

from DielectricWaveguide import dielectric_waveguide


def compute_mode_eigenvalues(ld, a, n_core, n_clad,
                             kinds=("TE", "TM", "HE", "EH"),
                             n_max=5, m_max=5,
                             use_snitzer_fallback=False,
                             verbose=True):
    """
    For a given fiber, compute eigenvalues (X, beta, neff)
    of TE/TM/HE/EH modes up to azimuthal order n_max
    and radial order m_max.

    Returns:
        fiber : dielectric_waveguide instance
        modes : list of dicts with keys:
                'kind', 'n', 'm', 'X', 'beta', 'neff'
    """
    fiber = dielectric_waveguide(ld=ld, a=a,
                                 n_core=n_core, n_clad=n_clad)

    if verbose:
        print(f"Fiber parameters:")
        print(f"  lambda = {ld:.3e} m")
        print(f"  a      = {a:.3e} m")
        print(f"  n_core = {n_core:.5f}")
        print(f"  n_clad = {n_clad:.5f}")
        print(f"  V      = {fiber.V:.4f}")
        print()

    modes = []

    for kind in kinds:
        kind = kind.upper()
        if kind in ("TE", "TM"):
            ns = [0]           # TE/TM: n=0 族
        else:
            ns = range(1, n_max + 1)   # HE/EH: n>=1

        for n in ns:
            for m in range(1, m_max + 1):
                try:
                    X, beta = fiber.solve_X_beta(kind, n, m,
                                                 use_snitzer_fallback=use_snitzer_fallback)
                except Exception as e:
                    # 该 (kind, n, m) 在当前 V 下不存在，就跳过
                    if verbose:
                        print(f"[skip] {kind} n={n} m={m}: {e}")
                    continue

                neff = beta / fiber.k0

                # 可选：只保留真正 guided 的模式
                if not (np.real(neff) < n_core and np.real(neff) > n_clad):
                    # 这一步可以注释掉，如果你也想看接近截止 / 边界的根
                    continue

                modes.append(
                    dict(kind=kind, n=n, m=m, X=float(np.real(X)),
                         beta=beta, neff=float(np.real(neff)))
                )
                if verbose:
                    print(f"{kind} n={n} m={m}: X={float(np.real(X)):.4f}, "
                          f"neff={float(np.real(neff)):.6f}")

    if verbose:
        print()
        print(f"Total guided modes found: {len(modes)}")

    return fiber, modes

def compute_all_guided_modes(ld, a, n_core, n_clad,
                             kinds=("TE", "TM", "HE", "EH"),
                             use_snitzer_fallback=False,
                             verbose=True):
    """
    自动搜索给定 fiber 参数下的 *全部* guided modes。

    逻辑：
      - TE/TM: 只扫 n=0, m=1,2,...
      - HE/EH: 从 n=1 开始往上扫；对于每个 n，m=1,2,...；
        如果在该 n 上一个 guided mode 都找不到，就停止该 family 的 n 扫描。
      - 对于某个 (kind, n)，当 m 增大到解失败或 neff<=n_clad 时停止该 n。

    返回:
        fiber : dielectric_waveguide 实例
        modes : list of dicts, 每个 dict 包含
                'kind', 'n', 'm', 'X', 'beta', 'neff'
    """
    fiber = dielectric_waveguide(ld=ld, a=a,
                                 n_core=n_core, n_clad=n_clad)

    if verbose:
        print(f"Fiber parameters:")
        print(f"  lambda = {ld:.3e} m")
        print(f"  a      = {a:.3e} m")
        print(f"  n_core = {n_core:.5f}")
        print(f"  n_clad = {n_clad:.5f}")
        print(f"  V      = {fiber.V:.4f}")
        print()

    modes = []

    for kind in kinds:
        kind = kind.upper()
        if kind in ("TE", "TM"):
            n_list = [0]   # TE/TM 只有 n=0
        else:
            n_list = []    # HE/EH: 我们用 while n=1,2,... 自动扫
        # ---- TE / TM ----
        if kind in ("TE", "TM"):
            for n in n_list:
                m = 1
                while True:
                    try:
                        X, beta = fiber.solve_X_beta(
                            kind, n, m,
                            use_snitzer_fallback=use_snitzer_fallback
                        )
                    except Exception as e:
                        if verbose:
                            print(f"[{kind}] stop at n={n}, m={m}: {e}")
                        break

                    neff = float(np.real(beta / fiber.k0))

                    # 只保留真正 guided 的模式
                    if neff <= n_clad or neff >= n_core:
                        # 这一级以及更高 m 都不会是 guided
                        if verbose:
                            print(f"[{kind}] cutoff at n={n}, m={m}, neff={neff:.6f}")
                        break

                    modes.append(
                        dict(kind=kind, n=n, m=m,
                             X=float(np.real(X)),
                             beta=beta,
                             neff=neff)
                    )
                    if verbose:
                        print(f"{kind} n={n} m={m}: X={float(np.real(X)):.4f}, "
                              f"neff={neff:.6f}")
                    m += 1

        # ---- HE / EH ----
        else:
            n = 1
            while True:
                found_any_for_this_n = False
                m = 1
                while True:
                    try:
                        X, beta = fiber.solve_X_beta(
                            kind, n, m,
                            use_snitzer_fallback=use_snitzer_fallback
                        )
                    except Exception as e:
                        if verbose:
                            print(f"[{kind}] stop (n={n}, m={m}) due to: {e}")
                        break

                    neff = float(np.real(beta / fiber.k0))

                    if neff <= n_clad or neff >= n_core:
                        if verbose:
                            print(f"[{kind}] cutoff at n={n}, m={m}, neff={neff:.6f}")
                        break

                    modes.append(
                        dict(kind=kind, n=n, m=m,
                             X=float(np.real(X)),
                             beta=beta,
                             neff=neff)
                    )
                    found_any_for_this_n = True
                    if verbose:
                        print(f"{kind} n={n} m={m}: X={float(np.real(X)):.4f}, "
                              f"neff={neff:.6f}")
                    m += 1

                # 这个 n 上完全没有 guided mode，就认为更大 n 也不会有
                if not found_any_for_this_n:
                    if verbose:
                        print(f"[{kind}] no guided modes for n={n}, stop scanning n.")
                    break

                n += 1

    if verbose:
        print()
        print(f"Total guided modes found: {len(modes)}")

    return fiber, modes


def plot_dispersion_roots(fiber, modes,
                          x_quantity="X",
                          y_quantity="neff",
                          title=None):
    """
    Scatter-plot of eigenvalues.

    x_quantity: 'X' or 'beta'
    y_quantity: 'neff' or 'beta'

    Typical use:
        x = X (0..V), y = neff (between n_clad and n_core)
    """

    x_lab = x_quantity
    y_lab = y_quantity

    # 颜色映射：不同 family 不同颜色
    color_map = {
        "HE": "C0",
        "EH": "C1",
        "TE": "C2",
        "TM": "C3",
    }
    marker_map = {
        "HE": "o",
        "EH": "s",
        "TE": "^",
        "TM": "v",
    }

    fig, ax = plt.subplots()

    for kind in ["HE", "EH", "TE", "TM"]:
        xs = []
        ys = []
        for md in modes:
            if md["kind"] != kind:
                continue
            if x_quantity.lower() == "x":
                xs.append(md["X"])
            elif x_quantity.lower() == "beta":
                xs.append(float(np.real(md["beta"])))
            else:
                raise ValueError("x_quantity must be 'X' or 'beta'")

            if y_quantity.lower() == "neff":
                ys.append(md["neff"])
            elif y_quantity.lower() == "beta":
                ys.append(float(np.real(md["beta"])))
            else:
                raise ValueError("y_quantity must be 'neff' or 'beta'")

        if len(xs) == 0:
            continue
        ax.scatter(xs, ys,
                   label=kind,
                   s=40,
                   marker=marker_map.get(kind, "o"),
                   color=color_map.get(kind, None),
                   edgecolors="k",
                   linewidths=0.5)

    if x_quantity.lower() == "x":
        ax.set_xlabel(r"$X = k_t a$")
        ax.set_xlim([0, fiber.V * 1.05])
    elif x_quantity.lower() == "beta":
        ax.set_xlabel(r"$\beta \,(\mathrm{m}^{-1})$")

    if y_quantity.lower() == "neff":
        ax.set_ylabel(r"$n_\mathrm{eff}$")
        ax.axhline(fiber.n_core, color="k", linestyle="--", linewidth=0.7)
        ax.axhline(fiber.n_clad, color="k", linestyle="--", linewidth=0.7)
    else:
        ax.set_ylabel(r"$\beta \,(\mathrm{m}^{-1})$")

    if title is None:
        title = (f"Dispersion roots: V = {fiber.V:.3f}, "
                 r"$n_1$" f"={fiber.n_core:.4f}, "
                 r"$n_2$" f"={fiber.n_clad:.4f}")
    ax.set_title(title)

    ax.legend()
    ax.grid(True, linestyle=":", linewidth=0.5)
    fig.tight_layout()
    plt.show()


# -------------------------------------------------
# example usage
# -------------------------------------------------
if __name__ == "__main__":
    # 你可以自己调这几个参数，让 V 落在 10~20 之间
    # 下面是一个示例：V 大概在这个区间
    ld = 633e-9           # wavelength [m]
    a = 25e-6              # core radius [m]
    n_core = 1.46
    n_clad = 1.44

    # 想确认 V，可先运行 compute_mode_eigenvalues 的 verbose 输出
    fiber, modes = compute_all_guided_modes(
        ld=ld,
        a=a,
        n_core=n_core,
        n_clad=n_clad,
        kinds=("TE", "TM", "HE", "EH"),
        use_snitzer_fallback=False,
        verbose=True
    )

    # 画 dispersion-root 分布图：X vs neff
    plot_dispersion_roots(
        fiber,
        modes,
        x_quantity="X",
        y_quantity="neff",
        title=None,
    )
