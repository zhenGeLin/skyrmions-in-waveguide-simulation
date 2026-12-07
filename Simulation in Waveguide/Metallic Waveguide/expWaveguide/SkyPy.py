#!/usr/bin/env python
# coding: utf-8


# SkyPy (short for SkyrmionPython) is a module of essential functions used in Skyrmion related computations
# Conventions used are:
    # 1. All vectors are column vectors, i.e. shape of (n,1)
    # 2. Conventions for spherical coordinates are as a numpy array with the convention
    #    (polar angle, azimuthal angle) and is denoted by appending a p
    # 3. x is used to denote coordinates in real space
    # 4. y is used to denote coordinates in the compactified space
    #     4a. yp is used to denote spherical coordinates on the compactified space
    #     4b. yz is a complex vector of shape (2,1) used to denote coordinates on the 2-torus
    
import numpy as np
import math
import cmath
import matplotlib.pyplot as plt


######################################## Stereographic Projections ########################################
# stereoS is the stereographic projection from the north pole
def stereoS(y, n=2):
    x = np.zeros((n,1))
    for i in range(n):
        x[i][0] = y[i][0]/(1-y[n][0]) 
    return x

# stereoN is the stereographic projection from the south pole
def stereoN(y, n=2):
    x = np.zeros((n,1))
    for i in range(n):
        x[i][0] = y[i][0]/(1+y[n][0]) 
    return x

# istereoS and istereoN are the respective inverse stereographic projection maps
def istereoS(x, n=2):
    y = np.zeros((n+1,1))
    c = np.matmul(np.transpose(x),x)[0][0]
    for i in range(n):
        y[i][0]=2*x[i][0]
    y[n][0] = c - 1
    y = y/(1+c)
    return y

def istereoN(x, n=2):
    y = np.zeros((n+1,1))
    c = np.matmul(np.transpose(x),x)[0][0]
    for i in range(n):
        y[i][0]=2*x[i][0]
    y[n][0] = 1-c
    y = y/(1+c)
    return y




######################################## General transformations ########################################
# coordinate transformations between cartesian and spherical
def cart2sph(y):
    az = math.atan2(y[1][0],y[0][0])
    theta = math.pi/2 - math.atan2(y[2][0], math.sqrt(y[0][0]**2 + y[1][0]**2))
    return np.array([theta, az])

def sph2cart(yp):
    y = np.zeros((3,1))
    y[0][0] = math.sin(yp[0])*math.cos(yp[1])
    y[1][0] = math.sin(yp[0])*math.sin(yp[1])
    y[2][0] = math.cos(yp[0])
    return y

# converting from circle of radius R to T periodic
def circ2per(x, T, R):
    r = np.linalg.norm(x)
    theta = math.atan2(x[1][0], x[0][0])
    xtemp = np.zeros((2,1))
    xtemp[0][0] = math.tan(math.pi*r/(2*R))*math.cos(theta)
    xtemp[1][0] = math.tan(math.pi*r/(2*R))*math.sin(theta)
    xtemp[0][0] = math.atan(xtemp[0][0])*T/math.pi
    xtemp[1][0] = math.atan(xtemp[1][0])*T/math.pi
    return xtemp

# converting from T periodic to circle of radius R
def per2circ(x, T, R):
    xtemp = np.tan(math.pi*x/T)
    r = np.linalg.norm(xtemp)
    theta = math.atan2(xtemp[1][0], xtemp[0][0])
    r = math.atan(r)*(2*R)/math.pi
    xtemp[0][0] = r*math.cos(theta)
    xtemp[1][0] = r*math.sin(theta)
    return xtemp


# Converting between Poincare sphere and (azimuth angle, ellipticity angle)
def poincare2ellipse(s):
    psi = 0.5*math.atan2(s[1][0], s[0][0])
    chi = 0.5*math.atan2(s[2][0], math.sqrt(s[0][0]**2+s[1][0]**2))
    return np.array([psi, chi])

def ellipse2poincare(ell):
    s = np.zeros((3,1))
    s[0][0] = math.cos(2*ell[0])*math.cos(2*ell[1])
    s[1][0] = math.sin(2*ell[0])*math.cos(2*ell[1])
    s[2][0] = math.sin(2*ell[1])
    return s
    
# Converting between (azimuth angle, ellipticity angle) and Jones matrix
def poincare2jones(s):
    jo = np.zeros((2,1), dtype=complex)
    jo[0][0] = math.sqrt((1+s[0][0])/2)
    if jo[0][0] == 0:
        jo[1][0] = (1+1j)/math.sqrt(2)
    else:
        jo[1][0] = s[1][0]+1j*s[2][0]
        jo[1][0] = jo[1][0]/(2*jo[0][0])
    return jo

def jones2poincare(jo):
    s = np.zeros((3,1))
    s[0][0] = abs(jo[0][0])**2 - abs(jo[1][0])**2
    s[1][0] = 2*(jo[0][0]*jo[1][0].conjugate()).real
    s[2][0] = -2*(jo[0][0]*jo[1][0].conjugate()).imag
    s = s/(abs(jo[0][0])**2 + abs(jo[1][0])**2)
    return s

# Hopf and inverse Hopf maps 
def Hopf(z):
    x = np.zeros([3,1])
    xtemp = 2*z[0][0]*(z[1][0].conjugate())
    x[0][0] = xtemp.real
    x[1][0] = xtemp.imag
    x[2][0] = abs(z[0][0])**2 - abs(z[1][0]**2)
    return x

def iHopf(x):
    pol = SkyPy.cart2sph(x)
    y = np.zeros([2,1], dtype=complex)
    eta = pol[0]/2
    y[0][0] = cmath.exp(1j*pol[1])*math.cos(eta)
    y[1][0] = math.sin(eta)
    return y



######################################## Skyrmion Field Generation ########################################
# a map of degree n from the 2-sphere to itself
def gn(y, n):
    if y.ndim == 1:
        return np.array([y[0], n*y[1]])
    else:
        yp = cart2sph(y)
        return sph2cart([yp[0], n*yp[1]])
    
# T periodic skyrmion field of degree n 
def SkyPeriodic(x, n, T=math.pi, R=np.eye(3)):
    xt = np.copy(x)
    a = math.floor((xt[0][0]+T/2)/T)
    b = math.floor((xt[1][0]+T/2)/T)
    xt[0][0] = xt[0][0]-a*T
    xt[1][0] = xt[1][0]-b*T
    if abs(xt[0][0])<T/2 and abs(xt[1][0])<T/2:
        xt[0][0] = math.tan(xt[0][0]*math.pi/T)
        xt[1][0] = math.tan(xt[1][0]*math.pi/T)
        y = istereoN(xt)
        return np.matmul(R, gn(y, n))
    else:
        S = np.zeros((3,1))
        S[2][0] = -1
        return np.matmul(R, S)
    
# T periodic skyrmion density calculated with central difference
def SkyPeriodicDensity(x, n, d=1e-6, T=math.pi, fdtype = "central2"):
    S0 = SkyPeriodic(x, n, T)
    ex = np.zeros((2,1))
    ey = np.zeros((2,1))
    ex[0][0] = 1
    ey[1][0] = 1
    if fdtype == "central4":
        pSpx = 1/(12*d)*(-SkyPeriodic(x+2*d*ex,n,T)+8*SkyPeriodic(x+d*ex,n,T)\
                         -8*SkyPeriodic(x-d*ex,n,T)+SkyPeriodic(x-2*d*ex,n,T))
        pSpy = 1/(12*d)*(-SkyPeriodic(x+2*d*ey,n,T)+8*SkyPeriodic(x+d*ey,n,T)\
                         -8*SkyPeriodic(x-d*ey,n,T)+SkyPeriodic(x-2*d*ey,n,T))
    else:
        pSpx = 1/(2*d)*(SkyPeriodic(x+d*ex,n,T)-SkyPeriodic(x-d*ex,n,T))
        pSpy = 1/(2*d)*(SkyPeriodic(x+d*ey,n,T)-SkyPeriodic(x-d*ey,n,T))
        
    return np.matmul(np.transpose(S0), np.cross(pSpx, pSpy, axis=0))

# Skyrmion density computed from electric field
    # E is a 2x1 numpy vector of [[Ex],[Ey]]
    # dEdx is a 2x1 numpy vector of [[dExdx],[dEydx]]
    # dEdy is a 2x1 numpy vector of [[dExdy],[dEydy]]
def SkyDensity(E, dEdx, dEdy):
    S0 = jones2poincare(E)
    A = abs(E[0][0])**2+abs(E[1][0])**2
    
    pSpx = np.zeros((3,1))
    C = 2*(dEdx[0][0]*E[0][0].conjugate()).real
    D = 2*(dEdx[1][0]*E[1][0].conjugate()).real
    pSpx[0][0] = (C-D-S0[0][0]*(C+D))/A
    pSpx[1][0] = (2*((dEdx[0][0]*E[1][0].conjugate()).real+(E[0][0]*dEdx[1][0].conjugate()).real)-S0[1][0]*(C+D))/A
    pSpx[2][0] = (-2*((dEdx[0][0]*E[1][0].conjugate()).imag+(E[0][0]*dEdx[1][0].conjugate()).imag)-S0[2][0]*(C+D))/A
    
    pSpy = np.zeros((3,1))
    C = 2*(dEdy[0][0]*E[0][0].conjugate()).real
    D = 2*(dEdy[1][0]*E[1][0].conjugate()).real
    pSpy[0][0] = (C-D-S0[0][0]*(C+D))/A
    pSpy[1][0] = (2*((dEdy[0][0]*E[1][0].conjugate()).real+(E[0][0]*dEdy[1][0].conjugate()).real)-S0[1][0]*(C+D))/A
    pSpy[2][0] = (-2*((dEdy[0][0]*E[1][0].conjugate()).imag+(E[0][0]*dEdy[1][0].conjugate()).imag)-S0[2][0]*(C+D))/A
    
    return np.matmul(np.transpose(S0), np.cross(pSpx, pSpy, axis=0))




######################################## Numerical Integration ########################################
# Cubature weights for Simpson rule (n must be odd)
def SimpsonWeights(n):
    weights = np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            if i == 0 or i == n-1:
                if j == 0 or j == n-1:
                    weights[i][j] = 1
                elif j%2 == 0:
                    weights[i][j] = 2
                else:
                    weights[i][j] = 4
            elif j == 0 or j == n-1:
                if i%2 == 0:
                    weights[i][j] = 2
                else:
                    weights[i][j] = 4
            else:
                if i%2 == 0 and j%2 == 0:
                    weights[i][j] = 4
                elif i%2 != 0 and j%2 != 0:
                    weights[i][j] = 16
                else:
                    weights[i][j] = 8
    return weights






######################################## Retarders and Diattenuators ########################################
# Diattenuator transform on poincare sphere
def diattenuate(s, kappa, P, returnP=False):
    snew = np.zeros((3,1))
    snew[0][0] = P*s[0][0]+math.cos(kappa)
    snew[1][0] = P*s[1][0]*math.sin(kappa)
    snew[2][0] = P*s[2][0]*math.sin(kappa)
    if returnP == False:
        return snew/np.linalg.norm(snew)
    else: return np.linalg.norm(snew)/(1+P*s[0][0]*math.cos(kappa))

# Retarder Jones matrix with retardance D and axis [cos(alpha)e^(-1j*delta/2); sin(alpha)e^(1j*delta/2)]
def RetarderJ(alpha, delta, D):
    J11 = math.cos(alpha)**2*cmath.exp(1j*D/2)+math.sin(alpha)**2*cmath.exp(-1j*D/2)
    J12 = 2*1j*math.cos(alpha)*math.sin(alpha)*math.sin(D/2)*cmath.exp(-1j*delta)
    return np.array([[J11, J12],[-np.conjugate(J12), np.conjugate(J11)]])

# Retarder Mueller Matrix from Jones 
def Spin(J):
    a = J[0][0].real
    b = J[0][0].imag
    c = J[1][0].real
    d = J[1][0].imag
    A = np.array([[0, 1, 0],[0, 0, 1],[1, 0, 0]])
    spin = np.array([[a**2-b**2-c**2+d**2, 2*a*b+2*c*d, -2*a*c+2*b*d],
                     [-2*a*b+2*c*d, a**2-b**2+c**2-d**2, 2*a*d+2*b*c],
                     [2*a*c+2*b*d, 2*b*c-2*a*d, a**2+b**2-c**2-d**2]])
    return (A.T)@spin@A

######################################## Skyrmion Density (Retarders and Diattenuators) ########################################
# T periodic skyrmion density with central difference
def SkyDcd(x, y, T, n, d=1e-6):
    x0 = np.array([[x],[y]])
    S0 = SkyPeriodic(x0, n, T)
    ex = np.zeros((2,1))
    ey = np.zeros((2,1))
    ex[0][0] = 1
    ey[1][0] = 1
    pSpx = 1/(2*d)*(SkyPeriodic(x0+d*ex,n,T)-SkyPeriodic(x0-d*ex,n,T))
    pSpy = 1/(2*d)*(SkyPeriodic(x0+d*ey,n,T)-SkyPeriodic(x0-d*ey,n,T))

    return np.matmul(np.transpose(S0), np.cross(pSpx, pSpy, axis=0))

# constant diattenuation & DOP with central difference
def diattenuateSkyDcd(x, y, T, n, kappa, P, d=1e-6):
    x0 = np.array([[x],[y]])
    S0 = diattenuate(SkyPeriodic(x0,n,T),kappa,P)
    
    ex = np.zeros((2,1))
    ey = np.zeros((2,1))
    ex[0][0] = 1
    ey[1][0] = 1
    pSpx = 1/(2*d)*(diattenuate(SkyPeriodic(x0+d*ex,n,T),kappa,P)-diattenuate(SkyPeriodic(x0-d*ex,n,T),kappa,P))
    pSpy = 1/(2*d)*(diattenuate(SkyPeriodic(x0+d*ey,n,T),kappa,P)-diattenuate(SkyPeriodic(x0-d*ey,n,T),kappa,P))

    return np.matmul(np.transpose(S0), np.cross(pSpx, pSpy, axis=0))

# inhomogenous diattenuation & DOP with central difference
def IdiattenuateSkyDcd(x, y, T, n, Ikappa, IP, d=1e-6):
    x0 = np.array([[x],[y]])
    S0 = diattenuate(SkyPeriodic(x0,n,T),Ikappa(x0),IP(x0))
    
    ex = np.zeros((2,1))
    ey = np.zeros((2,1))
    ex[0][0] = 1
    ey[1][0] = 1
    pSpx = 1/(2*d)*(diattenuate(SkyPeriodic(x0+d*ex,n,T),Ikappa(x0+d*ex),IP(x0+d*ex))-diattenuate(SkyPeriodic(x0-d*ex,n,T),Ikappa(x0-d*ex),IP(x0-d*ex)))
    pSpy = 1/(2*d)*(diattenuate(SkyPeriodic(x0+d*ey,n,T),Ikappa(x0+d*ey),IP(x0+d*ey))-diattenuate(SkyPeriodic(x0-d*ey,n,T),Ikappa(x0-d*ey),IP(x0-d*ey)))

    return np.matmul(np.transpose(S0), np.cross(pSpx, pSpy, axis=0))

# constant retarder & DOP with central difference
def retardSkyDcd(x, y, T, n, alpha, delta, D, d=1e-6):
    x0 = np.array([[x],[y]])
    M = Spin(RetarderJ(alpha, delta, D))
    S0 = M@SkyPeriodic(x0,n,T)
    
    ex = np.zeros((2,1))
    ey = np.zeros((2,1))
    ex[0][0] = 1
    ey[1][0] = 1
    pSpx = 1/(2*d)*(SkyPeriodic(x0+d*ex,n,T)-SkyPeriodic(x0-d*ex,n,T))
    pSpy = 1/(2*d)*(SkyPeriodic(x0+d*ey,n,T)-SkyPeriodic(x0-d*ey,n,T))
    pSpx = M@pSpx
    pSpy = M@pSpy

    return np.matmul(np.transpose(S0), np.cross(pSpx, pSpy, axis=0))

# inhomogenous retarder & DOP with central difference
def IretardSkyDcd(x, y, T, n, IM, d=1e-6):
    x0 = np.array([[x],[y]])
    S0 = IM(x0)@SkyPeriodic(x0,n,T)
    
    ex = np.zeros((2,1))
    ey = np.zeros((2,1))
    ex[0][0] = 1
    ey[1][0] = 1
    pSpx = 1/(2*d)*(IM(x0+d*ex)@SkyPeriodic(x0+d*ex,n,T)-IM(x0-d*ex)@SkyPeriodic(x0-d*ex,n,T))
    pSpy = 1/(2*d)*(IM(x0+d*ey)@SkyPeriodic(x0+d*ey,n,T)-IM(x0-d*ey)@SkyPeriodic(x0-d*ey,n,T))

    return np.matmul(np.transpose(S0), np.cross(pSpx, pSpy, axis=0))





######################################## General purpose filters ########################################
# normalised bump function centered at x0 with width a
def bump(x, x0=0, a=1):
    x = (x-x0)/a
    if -1<x and x<1:
        return math.exp(-1/(1-x**2)+1)
    return 0

# compute central difference of an arbitrary function
def central(f, x, d=1e-6):
    ex = np.zeros((2,1))
    ey = np.zeros((2,1))
    ex[0][0] = 1
    ey[1][0] = 1
    dfdx = 1/(2*d)*(f(x+d*ex)-f(x-d*ex))
    dfdy = 1/(2*d)*(f(x+d*ey)-f(x-d*ey))   
    return dfdx, dfdy

# general Skyrmion density calculation
def ISkyD(x, y, S, d=1e-6):
    x0 = np.array([[x],[y]])
    S0 = S(x0)
    
    pSpx, pSpy = central(S, x0, d)
    return np.matmul(np.transpose(S0), np.cross(pSpx, pSpy, axis=0))






######################################## Depolarising Media ########################################
def depol_class1(s, d0, d1, d2, d3, eps, P, returnP=False):
    snew = np.zeros((3,1))
    snew[0][0] = d1*s[0][0]
    snew[1][0] = d2*s[1][0]
    snew[2][0] = eps*d3*s[2][0]
    if returnP==False:
        return snew/np.linalg.norm(snew)
    else: return P*np.linalg.norm(snew)/d0
    
    
     



######################################## displays ########################################
# Special imshow for electric fields
def eshow(U):
    im = plt.imshow(np.transpose(np.abs(U)), origin='lower')
    plt.colorbar(im)
    plt.show()

# Special imshow for phase
def phaseshow(U):
    im = plt.imshow(np.transpose(np.angle(U)), origin='lower')
    plt.colorbar(im)
    plt.show()

