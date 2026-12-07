#!/usr/bin/env python
# coding: utf-8


# SkyGen (short for SkyrmionPython) is a module of essential functions used in Generalized Skyrmion related computations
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
import SkyPy
from scipy.integrate import nquad

def conv(S):
    return lambda x: S(x[0][0], x[1][0])

def cart2sph(s):
    return math.acos(s[2][0]), math.atan2(s[1][0], s[0][0])

def sph2cart(phi, theta):
    return np.array([[math.sin(phi)*math.cos(theta)],[math.sin(phi)*math.sin(theta)],[math.cos(phi)]])

def get_gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)

    gauss_pts = np.array(np.meshgrid(x,x,indexing='ij')).reshape(2,-1).T
    weights = (w*w[:,None]).ravel()
    return gauss_pts, weights

def gauss_integ(n, S, gen_weight, xlower=0, xupper=1, ylower=0, yupper=2*math.pi):
    sclx = (xupper-xlower)/2
    scly = (yupper-ylower)/2
    shiftx = (xupper+xlower)/2
    shifty = (yupper+ylower)/2
    integ = 0
    gauss_pts, weights = get_gauss(n)
    for i in range(weights.shape[0]):
        x = gauss_pts[i][0]*sclx+shiftx
        y = gauss_pts[i][1]*scly+shifty
        integ = integ + gen_weight(*cart2sph(S(x,y)))*SkyPy.ISkyD(x, y, conv(S))[0][0]*weights[i]
    integ = integ*sclx*scly
    return integ

def makeweights(stereo, X, r):
    return lambda phi, theta: 1 if(np.linalg.norm(stereo(sph2cart(phi, theta))-X)<r) else 0 

def processSkyNs(weights, S, num=100, xlower=0, xupper=1, ylower=0, yupper=2*math.pi, coeff=None):
    count=1
    options={'limit':100}
    integs=[]
    coeffs=[]
    for weight in weights:
        if coeff is None:
            coeff = nquad(lambda phi, theta: weight(phi, theta)*math.sin(phi), [[0, math.pi], [0, 2*math.pi]], opts=[options, options])[0]
        integ = SkyGen.gauss_integ(num, S, weight, xlower, xupper, ylower, yupper)
        print("count = {}".format(count))
        print("coeff = {}".format(coeff))
        print("integ = {}".format(integ))
        print("SkyN = {}\n".format(integ/coeff))
        count = count+1
        integs.append(integ)
        coeffs.append(coeff)
    return integs, coeffs

def get_genweight_params_curve(C, xave=None, yave=None):
    num = 300
    ths = np.linspace(0, 2*math.pi, num)
    
    if xave is None:
        x = np.zeros((num,))
        y = np.zeros((num,))
        for i in range(num):
            X = C(ths[i])
            x[i] = X[0][0]
            y[i] = X[1][0]

        xave = np.mean(x)
        yave = np.mean(y)
    Xave = np.array([[xave], [yave]])
    
    rinf = np.linalg.norm(C(0)-Xave)
    rsup = rinf
    for i in range(num-1):
        r = np.linalg.norm(C(ths[i])-Xave)
        if r < rinf:
            rinf = r
        if r > rsup:
            rsup = r

    rinf = rinf*0.95
    rsup = rsup/0.99
    return Xave, rinf, rsup

## R@v1=v2
def rotation(v1, v2):
    u = v1 / np.linalg.norm(v1)
    Ru = v2 / np.linalg.norm(v2)
    dim = u.size
    I = np.identity(dim)
    c = np.dot(u, Ru)
    eps = 1.0e-10
    if np.abs(c - 1.0) < eps:
        return I
    elif np.abs(c + 1.0) < eps:
        return -I
    else:
        K = np.outer(Ru, u) - np.outer(u, Ru)
        return I + K + (K @ K) / (1 + c)