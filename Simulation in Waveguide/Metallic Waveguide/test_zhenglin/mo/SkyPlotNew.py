import numpy as np
import math, cmath
import SkyPy

import matplotlib.pyplot as plt
import matplotlib as mpl
from colorsys import hls_to_rgb


def poincare2hue2(S):
    azim = math.atan2(S[1][0], S[0][0])/(2*math.pi)
    I=S[2][0]
    if I < -0.75:
        _x=(abs(0.5+0.5*I))**(0.4)
        c=hls_to_rgb(azim, _x, 0.6+0.3*SkyPy.bump(I, 0, 1))
        return c
    if I > 0.75:
        _x=(abs(0.5-0.5*I))**(0.9)
        return hls_to_rgb(azim, 1-_x, 0.6+0.3*SkyPy.bump(I, 0, 1))
    x0=(0.5-0.5*0.75)**(0.4)
    x1=(0.5-0.5*0.75)**(0.9)
    return hls_to_rgb(azim, 0.5*x0*(1-I/0.75)+0.5*(1-x1)*(1+I/0.75), 0.6+0.3*SkyPy.bump(I, 0, 1))


def plotHue(ax, Sky, num=100, xmin=-1, xmax=1, ymin=-1, ymax=1):
    x = np.linspace(xmin, xmax, num)
    y = np.linspace(ymin, ymax, num)
    Xs, Ys = np.meshgrid(x,y)
    Hue = np.zeros((num, num, 3))

    for i in range(num):
        for j in range(num):
            S = Sky(Xs[i][j],Ys[i][j])
            c = poincare2hue2(S)
            Hue[i][j][0] = c[0]
            Hue[i][j][1] = c[1]
            Hue[i][j][2] = c[2]

    Hue = np.clip(Hue, 0, 1)
    ax.pcolormesh(Xs, Ys, Hue, shading='gouraud')
    ax.grid(False)
    ax.axis('off')
    ax.set_xlim([xmin, xmax])
    ax.set_ylim([ymin, ymax])
    

def plotHuePolar(ax, Sky, num=100, rmax=1):
    R = np.linspace(0,rmax,num+1)
    R = R[1:]
    Theta = np.linspace(0,2*math.pi,num)
    R, Theta = np.meshgrid(R, Theta)
    Hue = np.zeros((num, num, 3))

    for i in range(num):
        for j in range(num):
            S = Sky(R[i][j], Theta[i][j])
            c = poincare2hue2(S)
            Hue[i][j][0] = c[0]
            Hue[i][j][1] = c[1]
            Hue[i][j][2] = c[2]

    Hue = np.clip(Hue, 0, 1)
    ax.pcolormesh(Theta, R, Hue, shading='gouraud')
    ax.grid(False)
    ax.axis('off')
    ax.set_ylim([0, rmax])
    
def plotlines2d(ax, S, numpts=100, coord="joint", **kwargs):
    ths = np.linspace(0, 2*math.pi, numpts)
    x = np.zeros((numpts,))
    y = np.zeros((numpts,))
    for i in range(numpts):
        if coord == "joint":
            X = S(ths[i])
            x[i] = X[0][0]
            y[i] = X[1][0]
        else: 
            X, Y = S(ths[i])
            x[i] = x[i]
            y[i] = Y
    ax.plot(x, y, **kwargs)
    
    
#### for 3d ####    
def makeax(fig, ang1=20, ang2=0):
    ax = fig.add_axes([0, 0, 1, 1], projection='3d')
    ax.set_xlim([-1,1])
    ax.set_ylim([-1,1])
    ax.set_zlim([-1,1])
    ax.view_init(ang1, ang2)
    ax.axis("off")
    return ax

def plotsurf(ax, S, surfres=100, **kwargs):
    u = np.linspace(0, 1, surfres)
    v = np.linspace(0, 1, surfres)
    xsurf = np.zeros((surfres, surfres))
    ysurf = np.zeros((surfres, surfres))
    zsurf = np.zeros((surfres, surfres))
    for i in range(surfres):
        for j in range(surfres):
            s = S(u[i],v[j])
            xsurf[i][j] = s[0][0]
            ysurf[i][j] = s[1][0]
            zsurf[i][j] = s[2][0]
            
    ax.plot_surface(0.98*xsurf, 0.98*ysurf, 0.98*zsurf,  rstride=4, cstride=4, linewidth=0, **kwargs)
    
def plotlines3d(ax, S, numpts, **kwargs):
    ths = np.linspace(0, 2*math.pi, numpts)
    x = np.zeros((numpts,))
    y = np.zeros((numpts,))
    z = np.zeros((numpts,))
    for i in range(numpts):
        s = S(ths[i])
        x[i] = s[0][0]
        y[i] = s[1][0]
        z[i] = s[2][0]
    ax.plot(x, y, z, **kwargs)

def sphere(u,v):
    phi = u*math.pi
    theta = v*2*math.pi
    return np.array([[math.sin(phi)*math.cos(theta)],[math.sin(phi)*math.sin(theta)],[math.cos(phi)]])
