# %%
import numpy as np
import math, cmath
import matplotlib.pyplot as plt
import datetime
import Waveguide, SkyPy, SkyPlotNew, SkyGen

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

# # %%
# wgmode1 = Waveguide.wgmode(m=2, n=1, Am=1, Bm=i, mode='TE')
# wgmode2 = Waveguide.wgmode(m=3, n=1, Am=1, Bm=i, mode='TE')
# wgs = [wgmode1, wgmode2]

# z = 0
# S = lambda r, theta: Stokes(r, theta, z, wgs)
# SkyD = lambda r, theta: SkyDensity(r, theta, z, wgs)
# processSkyN(SkyD, xupper=wgmode1.a)

# fig = plt.figure(figsize=(6,6))
# ax = fig.add_axes([0,0,1,1], projection='polar')
# SkyPlotNew.plotHuePolar(ax, S, rmax=wgmode1.a)
# plt.show()

# %%
num = 101
z = 0

a = np.linspace(0, 4, num)
b = np.linspace(0, 2*math.pi, num)

SkyNs = np.zeros((num, num))
config = np.zeros((num, num), dtype=complex)

count = 1
timestamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")

for i in range(num):
    for j in range(num):
        print("percent complete = {}%".format(count/(num**2)*100))
        coeff = a[i]*cmath.exp(1j*b[j])
        wgmode1 = Waveguide.wgmode(m=2, n=1, Am=1, Bm=i, mode='TE')
        wgmode2 = Waveguide.wgmode(m=3, n=1, Am=1, Bm=coeff, mode='TE')

        SkyD = lambda r, theta: SkyDensity(r, theta, z, [wgmode1, wgmode2])
        _, SkyN = processSkyN(SkyD, xupper=wgmode1.a)

        SkyNs[i,j] = SkyN
        config[i,j] = coeff

        print("\n")
        count = count+1

    np.save("data/superposition/{}-SkyN".format(timestamp), SkyNs)
    np.save("data/superposition/{}-config-polar".format(timestamp), config)


# %%
num = 101
z = 0

a = np.linspace(0, 4, num)
b = np.linspace(0, 2*math.pi, num)

SkyNs = np.zeros((num, num))
config = np.zeros((num, num), dtype=complex)

count = 1
timestamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")

for i in range(num):
    for j in range(num):
        print("percent complete = {}%".format(count/(num**2)*100))
        coeff = a[i]*cmath.exp(1j*b[j])
        wgmode1 = Waveguide.wgmode(m=2, n=1, Am=1, Bm=i, mode='TE')
        wgmode2 = Waveguide.wgmode(m=2, n=2, Am=1, Bm=coeff, mode='TE')

        SkyD = lambda r, theta: SkyDensity(r, theta, z, [wgmode1, wgmode2])
        _, SkyN = processSkyN(SkyD, xupper=wgmode1.a)

        SkyNs[i,j] = SkyN
        config[i,j] = coeff

        print("\n")
        count = count+1

    np.save("data/superposition/{}-SkyN".format(timestamp), SkyNs)
    np.save("data/superposition/{}-config-polar".format(timestamp), config)

# %%
timestamp="20250110-182853"

plotdata = np.load("data/superposition/{}-SkyN.npy".format(timestamp))
nearintdata = np.isclose(plotdata-np.round(plotdata), 0, atol=1e-4).astype(int)
configdata = np.load("data/superposition/{}-config-polar.npy".format(timestamp))

a = np.linspace(0, np.max(np.abs(configdata)), configdata.shape[0])
b = np.linspace(0, 2*math.pi, configdata.shape[0])
xhu = np.array([-0.7-1.5j, 1, 2.5j])
rhu = np.abs(xhu)
thethahu = np.angle(xhu)

fig = plt.figure(figsize=(6,6))
ax = fig.add_axes([0,0,1,1], projection='polar')
mp = ax.pcolormesh(b, a, plotdata, vmin=-3, vmax=2)
#ax.scatter(thethahu, rhu, color='r')
fig.colorbar(mp)
# ax.axis('off')
plt.show()

fig = plt.figure(figsize=(6,6))
ax = fig.add_axes([0,0,1,1], projection='polar')
mp = ax.pcolormesh(b, a, plotdata-np.round(plotdata))
#ax.scatter(thethahu, rhu, color='r')
fig.colorbar(mp)
# ax.axis('off')
plt.show()

fig = plt.figure(figsize=(6,6))
ax = fig.add_axes([0,0,1,1], projection='polar')
mp = ax.pcolormesh(b, a, nearintdata)
#ax.scatter(thethahu, rhu, color='r')
fig.colorbar(mp)
# ax.axis('off')
plt.show()

# %%
ind = np.argmax(plotdata)
print(plotdata[np.unravel_index(ind, nearintdata.shape)])
print(configdata[np.unravel_index(ind, nearintdata.shape)])


