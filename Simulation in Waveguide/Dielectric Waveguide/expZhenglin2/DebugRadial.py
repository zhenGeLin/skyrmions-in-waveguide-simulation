# DebugRadial.py
#
# Step 1: 在固定 phi 上，沿半径 r 采样，
#         打印归一化 Stokes (s1, s2, s3)，
#         用来检查某个 dmode 的偏振是否随 r 变化。
#
# 依赖:
#   - DielectricWaveguide.py 里的 dmode
#   - DielectricWaveguideMethods._jones_to_stokes_unit 或等价公式

import numpy as np

from DielectricWaveguide import dmode
from DielectricWaveguideMethods import _jones_to_stokes_unit


def debug_stokes_vs_r(md, phi0, a, nr=7, z=0.0):
    """
    md  : 某个 dmode 实例
    phi0: 固定角度 (rad)
    a   : 纤芯半径
    nr  : 采样多少个 r 点
    z   : 默认 z=0

    打印:
      r/a, s1, s2, s3  (已经是归一化后的 Stokes, 即 S1/S0, S2/S0, S3/S0)
    """
    print(f"=== Debug Stokes vs r for mode: {md.id} ===")
    print(f"phi0 = {phi0:.4f} rad\n")

    # 避开 r=0 的 1/r 奇点，从 0.05a 到 0.95a 采样
    rs = np.linspace(0.05 * a, 0.95 * a, nr)

    for r in rs:
        Ex, Ey, _, _ = md.get_Es(r, phi0, z)
        s1, s2, s3 = _jones_to_stokes_unit(Ex, Ey)   # 直接用你现成的函数
        print(f"r/a = {r/a:.3f}:  s1 = {s1:+.6f},  s2 = {s2:+.6f},  s3 = {s3:+.6f}")

    print("\n(如果这些 (s1,s2,s3) 几乎完全相同，说明偏振几乎不随 r 变；"
          "如果差别很大，说明有明显的径向依赖。)")


if __name__ == "__main__":
    # 这里的参数你可以改成和自己仿真一致的那组
    a = 25e-6
    n_core = 1.46
    n_clad = 1.44
    ld = 633e-9

    # 选择想要 debug 的 mode（随便改 kind/n/m）
    md = dmode(ld=ld, a=a,
               n_core=n_core, n_clad=n_clad,
               kind="HE", n=1, m=1)

    # 固定一个不是对称轴的角度，比如 0.37 rad
    phi0 = 0.37

    debug_stokes_vs_r(md, phi0, a, nr=7, z=0.0)
