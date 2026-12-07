import numpy as np
import math, cmath
import matplotlib.pyplot as plt
import Waveguide

# --------------------------------------------------------
# 1. 构造你关心的模式组合
# --------------------------------------------------------

def build_modes_for_coeff(coeff, z=0.0):
    # 你可以在这里切换组合
    # stabilizer TE11-like + scanned TE21-like
    wgmode_1 = Waveguide.wgmode(m=1, n=1, Am=1, Bm=coeff, mode='TE')   # stabilizer
    #wgmode_2 = Waveguide.wgmode(m=2, n=1, Am=1, Bm=coeff, mode='TE')   # scanned
    wgs_list = [wgmode_1]
    return wgs_list, wgmode_1.a, z


# --------------------------------------------------------
# 2. 计算在极坐标网格上的场
#    返回 r,theta 网格 + |E_t| + 对应的 x,y 网格
# --------------------------------------------------------

def sample_field_polar_to_cart(wgs_list, a, z, Nr=150, Nth=300):
    # 采样
    r_vals  = np.linspace(0.0, a, Nr)
    th_vals = np.linspace(0.0, 2*np.pi, Nth, endpoint=False)

    # 为了能画成圆，我们需要 2D 网格
    R, TH = np.meshgrid(r_vals, th_vals, indexing='ij')  # R[i,j]=r_i, TH[i,j]=theta_j

    Ex_total = np.zeros_like(R, dtype=complex)
    Ey_total = np.zeros_like(R, dtype=complex)

    # 对每个格点算 Ex,Ey
    for md in wgs_list:
        phase = np.exp(1j * md.kn * z)

        # 我们向量化调用：逐点调用 md.Ex/md.Ey 会很慢，
        # 但为了清晰先用双循环。如果太慢以后再优化。
        for ir, r in enumerate(r_vals):
            for it, th in enumerate(th_vals):
                Ex_mode = md.Ex(r, th)
                Ey_mode = md.Ey(r, th)
                Ex_total[ir, it] += Ex_mode * phase
                Ey_total[ir, it] += Ey_mode * phase

    # 计算 |E_t|
    Et_mag = np.sqrt(np.abs(Ex_total)**2 + np.abs(Ey_total)**2)

    # 极坐标 -> 笛卡尔
    X = R * np.cos(TH)
    Y = R * np.sin(TH)

    return X, Y, Et_mag


# --------------------------------------------------------
# 3. 画出真实横截面的 colormap
# --------------------------------------------------------

def plot_Et_cross_section(coeff, Nr=150, Nth=300, vmax_clip=None):
    wgs_list, a, z = build_modes_for_coeff(coeff)

    X, Y, Et_mag = sample_field_polar_to_cart(wgs_list, a, z, Nr=Nr, Nth=Nth)

    # 数值信息
    Et_min = np.nanmin(Et_mag)
    Et_max = np.nanmax(Et_mag)
    print(f"Bm = {coeff}, |E_t| min={Et_min}, max={Et_max}")

    # 如果存在超大爆炸值，我们可以裁一下颜色上限，方便看结构
    vmin = 0
    vmax = vmax_clip if vmax_clip is not None else Et_max

    plt.figure(figsize=(6,6))
    # pcolormesh 需要网格点是 (Ny,Nx) 排列，我们已经有 X,Y,Et_mag 形状都是 (Nr,Nth)
    # shading='auto' 让它自动处理 cell 对齐
    pcm = plt.pcolormesh(X, Y, Et_mag,
                         shading='auto',
                         cmap='turbo',
                         vmin=vmin,
                         vmax=vmax)

    plt.gca().set_aspect('equal', 'box')
    plt.xlabel("x")
    plt.ylabel("y")
    plt.title(f"|E_t(x,y)|  for  Bm={coeff}")
    cbar = plt.colorbar(pcm)
    cbar.set_label("|E_t| magnitude")
    plt.tight_layout()
    plt.show()

    return X, Y, Et_mag


# --------------------------------------------------------
# 4. 示例运行
# --------------------------------------------------------

if __name__ == "__main__":
    # 试几个不同的 modal coefficient
    plot_Et_cross_section(coeff=0.25+0j)
    #plot_Et_cross_section(coeff=1+1j)
    #plot_Et_cross_section(coeff=4+0j)
