import numpy as np
import os
import datetime
import math, cmath
import matplotlib.pyplot as plt
import Waveguide, SkyPy, SkyPlotNew, SkyGen

########################################
# Helper 1: build total Ex,Ey on an r,theta grid
########################################

def Stokes(r, theta, z, wgmodes):
    cnt = len(wgmodes)
    Ex = 0
    Ey = 0
    for i in range(cnt):
        kn = wgmodes[i].kn
        fctr = cmath.exp(1j*kn*z)
        Ex += wgmodes[i].Ex(r, theta)*fctr
        Ey += wgmodes[i].Ey(r, theta)*fctr
    return SkyPy.jones2poincare(np.array([[Ex],[Ey]]))

def SkyDensity(r, theta, z, wgmodes):
    cnt = len(wgmodes)
    Ex = 0
    Ey = 0
    dExdx = 0
    dEydx = 0
    dExdy = 0
    dEydy = 0
    for i in range(cnt):
        kn = wgmodes[i].kn
        fctr = cmath.exp(1j*kn*z)
        Ext, Eyt, dEdxt, dEdyt = wgmodes[i].get_Es(r, theta)
        Ex += Ext*fctr
        Ey += Eyt*fctr
        dExdx += dEdxt[0]*fctr
        dEydx += dEdxt[1]*fctr
        dExdy += dEdyt[0]*fctr
        dEydy += dEdyt[1]*fctr
    Stemp = SkyPy.jones2poincare(np.array([[Ex],[Ey]]))
    
    return r*SkyPy.SkyDensity(np.array([[Ex], [Ey]]), np.array([[dExdx],[dEydx]]), np.array([[dExdy],[dEydy]]))

def gauss_integ(n, SkyD, xlower=0, xupper=1, ylower=0, yupper=2*math.pi):
    sclx = (xupper-xlower)/2
    scly = (yupper-ylower)/2
    shiftx = (xupper+xlower)/2
    shifty = (yupper+ylower)/2
    integ = 0
    gauss_pts, weights = SkyGen.get_gauss(n)
    for i in range(weights.shape[0]):
        x = gauss_pts[i][0]*sclx+shiftx
        y = gauss_pts[i][1]*scly+shifty
        integ = integ + SkyD(x,y)[0][0]*weights[i]
    integ = integ*sclx*scly
    return integ

def processSkyN(SkyD, num=100, xlower=0, xupper=1, ylower=0, yupper=2*math.pi):
    coeff = 4*math.pi
    integ = gauss_integ(num, SkyD, xlower, xupper, ylower, yupper)
    print("integ = {}".format(integ))
    print("SkyN = {}".format(integ/coeff))
    return integ, integ/coeff

def total_field_on_grid(wgs_list, z, a, Nr=64, Nth=128, inner_frac=0.02):
    """
    Build total Ex,Ey over an (r,theta) grid, *excluding* the very center
    (r < inner_frac * a) because the cylindrical field formula can blow up
    numerically there even if the physical limit is finite.

    wgs_list : list of wgmode objects
    z        : float, propagation distance
    a        : float, waveguide radius
    Nr, Nth  : grid resolution
    inner_frac : float, ignored inner core fraction of radius
    """

    r_min = inner_frac * a
    r_vals  = np.linspace(r_min, a, Nr)
    th_vals = np.linspace(0.0, 2*np.pi, Nth, endpoint=False)

    Ex_grid = np.zeros((Nr, Nth), dtype=complex)
    Ey_grid = np.zeros((Nr, Nth), dtype=complex)

    for ir, r in enumerate(r_vals):
        for it, th in enumerate(th_vals):

            Ex_total = 0.0 + 0.0j
            Ey_total = 0.0 + 0.0j

            for md in wgs_list:
                # evaluate mode fields
                Ex_mode = md.Ex(r, th)
                Ey_mode = md.Ey(r, th)

                # add z dependence using md.kn (like you do in Stokes)
                phase = cmath.exp(1j * md.kn * z)

                Ex_total += Ex_mode * phase
                Ey_total += Ey_mode * phase

            # sanitize obviously-broken values (nan/inf)
            if not np.isfinite(Ex_total):
                Ex_total = 0.0 + 0.0j
            if not np.isfinite(Ey_total):
                Ey_total = 0.0 + 0.0j

            Ex_grid[ir, it] = Ex_total
            Ey_grid[ir, it] = Ey_total

    # final cleanup: replace any remaining nan/inf with 0
    Ex_grid = np.nan_to_num(Ex_grid, nan=0.0, posinf=0.0, neginf=0.0)
    Ey_grid = np.nan_to_num(Ey_grid, nan=0.0, posinf=0.0, neginf=0.0)

    return Ex_grid, Ey_grid


def compute_min_Et(Ex_grid, Ey_grid):
    Et_mag = np.sqrt(np.abs(Ex_grid)**2 + np.abs(Ey_grid)**2)
    # 如果还有零散的nan，就清掉
    Et_mag = np.nan_to_num(Et_mag, nan=np.inf, posinf=np.inf, neginf=np.inf)
    return float(np.min(Et_mag))


########################################
# Your existing Skyrmion pipeline hooks
########################################
# I am assuming you already have:
#   - SkyDensity(r, theta, z, wgs_list)
#   - processSkyN(SkyD, xupper)
# exactly like in your screenshot.
#
# Explanation:
#   SkyDensity(...) : returns local skyrmion density at (r,theta) for the given list of modes
#   processSkyN(SkyD, xupper=wgmode_1.a) : integrates SkyD over the disk of radius a
#
# We're going to reuse those unchanged.


########################################
# Main parameter sweep
########################################

def run_sweep():
    # sweep resolution in complex plane of the modal coefficient
    num = 20

    # propagation distance we evaluate at
    # (z = 0 reproduces your current code, but leaving it here so you can later study z>0)
    z = 0.0

    # complex-plane scan range for the TE21 internal coefficient (what you called "coeff")
    # a[i] will be Re part, b[j] will be Im part
    a_vals = np.linspace(-3, 3, num)
    b_vals = np.linspace(-3, 3, num)

    # storage
    SkyNs  = np.zeros((num, num))
    minEt  = np.zeros((num, num))
    config = np.zeros((num, num), dtype=complex)

    count = 1
    total_ct = num * num

    for i in range(num):
        for j in range(num):

            # progress info
            print("percent complete = {:.2f}%".format(count / total_ct * 100.0))

            coeff = a_vals[i] + 1j * b_vals[j]    # TE21 B coefficient (Bm)

            # -----------------------------
            # build the modes for this coeff
            # -----------------------------
            #
            # wgmode(
            #   m=..., n=..., Am=..., Bm=..., C=..., mode='TE' or 'TM'
            # )
            #
            # from Waveguide.py:
            #   - Am, Bm are the internal angular weights (e^{+imθ} and e^{-imθ})
            #   - C is overall complex scale factor (we'll leave it at default 1 if not specified)
            #
            # In your screenshot you used:
            #   wgmode_1 = wgmode(m=1, n=1, Am=4, Bm=0, mode='TE')
            #   wgmode_2 = wgmode(m=2, n=1, Am=1, Bm=coeff, mode='TE')
            #
            # I'll keep exactly that, assuming those Am choices are intentional.

            wgmode_1 = Waveguide.wgmode(m=1, n=1, Am=1, Bm=coeff,     mode='TE')
            #wgmode_2 = Waveguide.wgmode(m=2, n=1, Am=1, Bm=coeff, mode='TE')

            # list of excited modes
            wgs_test = [wgmode_1]

            # -----------------------------
            # Skyrmion number (unchanged)
            # -----------------------------
            # SkyD must be a function of (r,theta) returning local skyrmion density.
            # Your code used:
            #   SkyD = lambda r, theta: SkyDensity(r, theta, z, wgs_test)
            # and then:
            #   _, SkyN = processSkyN(SkyD, xupper=wgmode_1.a)
            #
            SkyD = lambda r, theta: SkyDensity(r, theta, z, wgs_test)

            # processSkyN returns (SkyDensityGrid?, SkyN) in your comment,
            # we only store SkyN
            _, SkyN_val = processSkyN(SkyD, xupper=wgmode_1.a)

            SkyNs[i, j]  = SkyN_val
            config[i, j] = coeff

            # -----------------------------
            # NEW: compute min|E_t|
            # -----------------------------
            # We'll sample Ex,Ey on an (r,theta) grid that spans the full core radius
            # wgmode_1.a should be the waveguide radius (Waveguide.waveguide.a)
            #
            Ex_grid, Ey_grid = total_field_on_grid(
                wgs_list = wgs_test,
                z        = z,
                a        = wgmode_1.a,
                Nr       = 64,     # you can increase later if needed
                Nth      = 128
            )
            # --- DEBUG print ---
            print("Ex_grid shape:", Ex_grid.shape, "Ey_grid shape:", Ey_grid.shape)
            print("Ex_grid real range:", np.nanmin(np.real(Ex_grid)), "→", np.nanmax(np.real(Ex_grid)))
            print("Ey_grid real range:", np.nanmin(np.real(Ey_grid)), "→", np.nanmax(np.real(Ey_grid)))
            print("Ex_grid imag range:", np.nanmin(np.imag(Ex_grid)), "→", np.nanmax(np.imag(Ex_grid)))
            print("Ey_grid imag range:", np.nanmin(np.imag(Ey_grid)), "→", np.nanmax(np.imag(Ey_grid)))


            minEt_val = compute_min_Et(Ex_grid, Ey_grid)
            minEt[i, j] = minEt_val
            print(minEt[i, j])

            count += 1
            print("")  # newline for readability

    # -----------------------------
    # save results
    # -----------------------------
    outdir = "data/m=1n=1"
    os.makedirs(outdir, exist_ok=True)

    timestamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")

    np.save(f"{outdir}/{timestamp}-SkyN.npy",   SkyNs)
    np.save(f"{outdir}/{timestamp}-minEt.npy",  minEt)
    np.save(f"{outdir}/{timestamp}-config.npy", config)

    print("Done. Saved:")
    print("  SkyN  ->", f"{outdir}/{timestamp}-SkyN.npy")
    print("  minEt ->", f"{outdir}/{timestamp}-minEt.npy")
    print("  config->", f"{outdir}/{timestamp}-config.npy")


########################################
# Execute if run as script
########################################

if __name__ == "__main__":
    run_sweep()
