# DispersionDebug_simple.py
#
# Visual debugger for solve_X_beta:
# plot the SAME dispersion function f(X) used internally,
# and mark the root X_root found by solve_X_beta.

import numpy as np
import matplotlib.pyplot as plt

from DielectricWaveguide import dielectric_waveguide


def debug_mode(ld, a, n_core, n_clad,
               kind, n, m,
               X_samples=5000):
    """
    对单个模式 (kind, n, m) debug:
      1) 用 solve_X_beta 找 X_root 和 beta
      2) 计算 neff = beta / k0
      3) 对 HE/EH 给出弱导近似下的 B/A ≈ ± beta/(ω μ0)
      4) 在 (0, V) 区间画 f(X)，并标出 X_root
    """
    fib = dielectric_waveguide(ld=ld, a=a,
                               n_core=n_core, n_clad=n_clad)
    print(f"Fiber: V = {fib.V:.4f}")

    # 1) solve_X_beta
    X_root, beta = fib.solve_X_beta(kind, n, m)
    beta_real = float(np.real(beta))
    neff = beta_real / fib.k0

    # 2) B/A（只对 HE/EH 有意义）
    kind_up = kind.upper()
    B_over_A = None
    if kind_up in ("HE", "EH"):
        c0 = 299792458.0
        mu0 = 4e-7 * np.pi
        omega = c0 * fib.k0          # k0 = omega / c0

        sign = -1.0 if kind_up == "EH" else +1.0   # HE: +, EH: -
        B_over_A = sign * beta_real / (omega * mu0)

    # 控制台输出
    print(f"{kind_up}_{n}_{m}:")
    print(f"  X_root = {X_root:.6f}")
    print(f"  beta   = {beta_real:.6e}  [1/m]")
    print(f"  neff   = {neff:.8f}")
    if B_over_A is not None:
        print(f"  (B/A)_weak ≈ {B_over_A:.6e}  [dimensionless]")
    else:
        print(f"  (B/A)_weak : N/A (only defined for HE/EH)")
    print()

    # 3) 在 (0, V) 上画 f(X)
    xs = np.linspace(1e-6, fib.V * 0.999999, X_samples)
    fs = np.array([fib.dispersion_residual(kind_up, n, x) for x in xs],
                  dtype=float)

    f_clip = np.clip(fs, -1e3, 1e3)

    fig, ax = plt.subplots(figsize=(9, 4))
    ax.plot(xs, f_clip, label="f(X) (clipped)")
    ax.axhline(0.0, color="k", linestyle="--", linewidth=0.8)

    # 标出 X_root
    ax.axvline(X_root, color="r", linestyle="--",
               label=f"X_root = {X_root:.4f}")

    # 标题里也带上 neff 和 B/A（如果有）
    title = rf"Dispersion residual for {kind_up}_{n}_{m}" + "\n" + \
            rf"$X={X_root:.4f},\ \beta={beta_real:.3e}\ \mathrm{{m^{{-1}}}},\ n_\mathrm{{eff}}={neff:.6f}$"
    if B_over_A is not None:
        title += rf",\ (B/A)_\mathrm{{weak}}\approx{B_over_A:.3e}"

    ax.set_xlabel(r"$X = k_t a$")
    ax.set_ylabel(r"f(X)\ \mathrm{(same\ as\ solve\_X\_beta)}")
    ax.set_title(title)
    ax.legend()
    ax.grid(True, linestyle=":")

    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    # 和 spectrum 一致的参数
    ld = 633e-9
    a  = 10e-6
    n_core = 1.46
    n_clad = 1.45

    # 例如：验证 HE_8_13
    debug_mode(ld, a, n_core, n_clad,
               kind="EH", n=2, m=1)
