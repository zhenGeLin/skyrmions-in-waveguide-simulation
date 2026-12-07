import numpy as np

def compute_B_over_A_WGA(beta, omega, mu0=4e-7*np.pi, sign_branch=+1):
    """
    Compute B/A under the weakly guiding approximation (WGA).

    In WGA, we use the approximate identity
        (Jm'/(X Jm) + Km'/(Y Km)) ≈ sign_branch * m * (1/X^2 + 1/Y^2)
    which leads to
        B/A ≈ - beta / (omega * mu0) / sign_branch

    Parameters
    ----------
    beta : float
        Propagation constant of the mode (from WGA dispersion).
    omega : float
        Angular frequency = 2*pi*f.
    mu0 : float, optional
        Vacuum permeability (default 4π×10^-7 H/m).
    sign_branch : int, optional
        +1  or  -1, indicating which sign you chose in the WGA dispersion:
            (Jm'/(X Jm) + Km'/(Y Km)) = sign_branch * m * (1/X^2 + 1/Y^2)

    Returns
    -------
    B_over_A : float
        Approximate ratio B/A under WGA.
    """
    if sign_branch not in (+1, -1):
        raise ValueError("sign_branch must be +1 or -1.")

    # Derived from:
    # B/A = - (m * beta / (omega * mu0)) *
    #       (1/X^2 + 1/Y^2) / [ sign_branch * m * (1/X^2 + 1/Y^2) ]
    #     = - beta / (omega * mu0) / sign_branch
    return - beta / (omega * mu0) / sign_branch


# 示例用法（你根据自己的模式 & 分支改一改）:
if __name__ == "__main__":
    wavelength = 633e-9
    c = 3e8
    omega = 2 * np.pi * c / wavelength
    mu0 = 4e-7 * np.pi

    # 假设某个 LP 模求出了 beta
    beta = 6

    # 假设你在弱导色散里用了 "+" 分支：
    B_over_A_plus = compute_B_over_A_WGA(beta, omega, mu0, sign_branch=+1)

    # 如果是 "-" 分支：
    B_over_A_minus = compute_B_over_A_WGA(beta, omega, mu0, sign_branch=-1)

    print("B/A for + branch =", B_over_A_plus)
    print("B/A for - branch =", B_over_A_minus)
