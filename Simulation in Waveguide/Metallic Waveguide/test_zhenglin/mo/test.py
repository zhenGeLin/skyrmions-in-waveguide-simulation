# %%
import numpy as np
import math, cmath
import matplotlib.pyplot as plt
import datetime
import Waveguide, SkyPy, SkyPlotNew, SkyGen

from pathlib import Path

# %%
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

z=0
wgmode = Waveguide.wgmode(m=2, n=1, Am=4, Bm=8, mode='TE')

SkyD = lambda r, theta: SkyDensity(r, theta, z, [wgmode])
_, SkyN = processSkyN(SkyD, xupper=wgmode.a)




