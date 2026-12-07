import numpy as np
import math, cmath
import SkyPy
from scipy.special import jvp
from scipy.special import jn_zeros, jnp_zeros

# evaluate J_v(z)/z for v=1,2,...
def jvz(v, z):
    return 1/(2*v)*(jvp(v+1, z, n=0)+jvp(v-1, z, n=0))

def pol2cart(Er, Etheta, theta): 
    Ex = math.cos(theta)*Er - math.sin(theta)*Etheta
    Ey = math.sin(theta)*Er + math.cos(theta)*Etheta
    return Ex, Ey

# c = cos, s = sin, zeta = 1/r, zeta2 = 1/r^2
def get_consts(r, theta):
    return math.cos(theta), math.sin(theta), 1/r, (1/r)**2

def depack_consts(consts, r, theta):
    if consts is None:
        return get_consts(r, theta)
    else: return consts[0], consts[1], consts[2], consts[3]

# chain rule for partial derivatives
def partialx(r, theta, dr, dtheta, consts=None):
    c, s, zeta, _ = depack_consts(consts, r, theta)
    return c*dr(r, theta)-zeta*s*dtheta(r, theta)

def partialy(r, theta, dr, dtheta, consts=None):
    c, s, zeta, _ = depack_consts(consts, r, theta)
    return s*dr(r,theta)+zeta*c*dtheta(r, theta)

def partialx2(r, theta, dr, dtheta, dr2, drtheta, dtheta2, consts=None):
    c, s, zeta, zeta2 = depack_consts(consts, r, theta)
    return c**2*dr2(r, theta)-2*zeta*s*c*drtheta(r, theta) \
            +zeta2*s**2*dtheta2(r, theta)+zeta*s**2*dr(r,theta) \
            +2*zeta2*s*c*dtheta(r, theta)
        
def partialy2(r, theta, dr, dtheta, dr2, drtheta, dtheta2, consts=None):
    c, s, zeta, zeta2 = depack_consts(consts, r, theta)
    return s**2*dr2(r, theta)+2*zeta*s*c*drtheta(r, theta) \
            +zeta2*c**2*dtheta2(r, theta)+zeta*c**2*dr(r,theta) \
            -2*zeta2*s*c*dtheta(r, theta)
        
def partialxy(r, theta, dr, dtheta, dr2, drtheta, dtheta2, consts=None):
    c, s, zeta, zeta2 = depack_consts(consts, r, theta)
    return s*c*dr2(r,theta)+zeta*(c**2-s**2)*drtheta(r,theta) \
            -zeta2*s*c*dtheta2(r,theta)-zeta*s*c*dr(r,theta) \
            -zeta2*(c**2-s**2)*dtheta(r,theta)

def testmode(md, r, theta):
    Ex, Ey, dEdx, dEdy = md.get_Es(r, theta)
    print("Ex = {}".format(Ex))
    print("Ey = {}".format(Ey))
    print("dExdx = {}".format(dEdx[0]))
    print("dEydx = {}".format(dEdx[1]))
    print("dExdy = {}".format(dEdy[0]))
    print("dEydy = {}".format(dEdy[1]))

class waveguide:
    c = 299792458
    def __init__(self, ld=633e-9, a=50e-6):
        self.ld = ld
        self.k = 2*math.pi/ld
        #self.w = self.k*self.c
        self.w = self.k
        self.a = a
    
    #get pmnp = nth zero of Jm' and kn for TE modes and get pmn = nth zero of Jm and kn for TM modes
    def get_kn(self, m, n, mode='TE'):
        if mode == 'TE':
            pmnp = jnp_zeros(m, n)[-1]             
            tmp = self.k**2 - (pmnp/self.a)**2
            if tmp >= 0:
                return pmnp, math.sqrt(tmp)
            #if evanescent, get decaying solution
            return pmnp, cmath.sqrt(complex(tmp, 0.0))
        pmn = jn_zeros(m, n)[-1]
        tmp = self.k**2 - (pmn/self.a)**2
        if tmp >= 0:
            return pmn, math.sqrt(tmp)
        #if evanescent, get decaying solution
        return pmn, cmath.sqrt(complex(tmp, 0.0))
    
    def get_coeff(self, m, n, C, mode='TE'):
        _, kn = self.get_kn(m, n, mode)
        return C*1j/(self.k**2-kn**2)
    
    ###################################################################################################
    
    #get Theta solution
    def Theta(self, theta, m, Am=1, Bm=0):
        if m == 0:
            if isinstance(theta, np.ndarray):
                return Am*np.ones(theta.shape)
            return Am
        return Am*np.exp(1j*m*theta)+Bm*np.exp(-1j*m*theta)
    
    #get dTheta/dtheta
    def dTheta(self, theta, m, Am=1, Bm=0):
        if m == 0:
            if isinstance(theta, np.ndarray):
                return np.zeros(theta.shape)
            return 0
        return 1j*m*(Am*np.exp(1j*m*theta)-Bm*np.exp(-1j*m*theta))
    
    #get d2Theta/dtheta2
    def d2Theta(self, theta, m, Am=1, Bm=0):
        if m == 0:
            if isinstance(theta, np.ndarray):
                return np.zeros(theta.shape)
            return 0
        return -(m**2)*(Am*np.exp(1j*m*theta)+Bm*np.exp(-1j*m*theta))
    
    ###################################################################################################
    
    # get Bz for TE and Ez for TM
    def Uz(self, r, theta, m, n, Am=1, Bm=0, C=1, mode='TE'):
        fctr, _ = self.get_kn(m, n, mode)
        return self.Theta(theta, m, Am, Bm)*jvp(m, r*fctr/self.a, 0)
    
    # get dUz/dr
    def Uzdr(self, r, theta, m, n, Am=1, Bm=0, C=1, mode='TE'):
        fctr, _ = self.get_kn(m, n, mode)
        return (fctr/self.a)*self.Theta(theta, m, Am, Bm)*jvp(m, r*fctr/self.a, 1)
    
    # get dUz/dtheta
    def Uzdtheta(self, r, theta, m, n, Am=1, Bm=0, C=1, mode='TE'):
        fctr, _ = self.get_kn(m, n, mode)
        return self.dTheta(theta, m, Am, Bm)*jvp(m, r*fctr/self.a, 0)
    
    # get d2Uz/dr2
    def Uzdr2(self, r, theta, m, n, Am=1, Bm=0, C=1, mode='TE'):
        fctr, _ = self.get_kn(m, n, mode)
        return (fctr/self.a)**2*self.Theta(theta, m, Am, Bm)*jvp(m, r*fctr/self.a, 2)
    
    # get d2Uz/drdtheta
    def Uzdrdtheta(self, r, theta, m, n, Am=1, Bm=0, C=1, mode='TE'):
        fctr, _ = self.get_kn(m, n, mode)
        return (fctr/self.a)*self.dTheta(theta, m, Am, Bm)*jvp(m, r*fctr/self.a, 1)
    
    # get d2Uz/dtheta2
    def Uzdtheta2(self, r, theta, m, n, Am=1, Bm=0, C=1, mode='TE'):
        fctr, _ = self.get_kn(m, n, mode)
        return self.d2Theta(theta, m, Am, Bm)*jvp(m, r*fctr/self.a, 0)
    
    def Ex(self, r, theta, m, n, Am=1, Bm=0, C=1, mode='TE', consts=None):
        fctr, kn = self.get_kn(m, n, mode)
        coeff = self.get_coeff(m, n, C, mode)
        if mode == 'TE':
            Ex = coeff*self.w*partialy(r, theta, lambda r, theta: self.Uzdr(r, theta, m, n, Am, Bm, C, mode), 
                                                 lambda r, theta: self.Uzdtheta(r, theta, m, n, Am, Bm, C, mode), consts)
            return Ex
        Ex = coeff*kn*partialx(r, theta, lambda r, theta: self.Uzdr(r, theta, m, n, Am, Bm, C, mode), 
                                         lambda r, theta: self.Uzdtheta(r, theta, m, n, Am, Bm, C, mode), consts)
        return Ex
        
    def Ey(self, r, theta, m, n, Am=1, Bm=0, C=1, mode='TE', consts=None):
        fctr, kn = self.get_kn(m, n, mode)
        coeff = self.get_coeff(m, n, C, mode)
        if mode == 'TE':
            Ey = -coeff*self.w*partialx(r, theta, lambda r, theta: self.Uzdr(r, theta, m, n, Am, Bm, C, mode), 
                                                  lambda r, theta: self.Uzdtheta(r, theta, m, n, Am, Bm, C, mode), consts)
            return Ey
        Ey = coeff*kn*partialy(r, theta, lambda r, theta: self.Uzdr(r, theta, m, n, Am, Bm, C, mode), 
                                         lambda r, theta: self.Uzdtheta(r, theta, m, n, Am, Bm, C, mode), consts)
        return Ey
    
    def dEdx(self, r, theta, m, n, Am=1, Bm=0, C=1, mode='TE', consts=None):
        fctr, kn = self.get_kn(m, n, mode)
        coeff = self.get_coeff(m, n, C, mode)
        if mode == 'TE':
            dExdx = coeff*self.w*partialxy(r, theta, lambda r, theta: self.Uzdr(r, theta, m, n, Am, Bm, C, mode),
                                                     lambda r, theta: self.Uzdtheta(r, theta, m, n, Am, Bm, C, mode),
                                                     lambda r, theta: self.Uzdr2(r, theta, m, n, Am, Bm, C, mode),
                                                     lambda r, theta: self.Uzdrdtheta(r, theta, m, n, Am, Bm, C, mode),
                                                     lambda r, theta: self.Uzdtheta2(r, theta, m, n, Am, Bm, C, mode), consts)
            dEydx = -coeff*self.w*partialx2(r, theta, lambda r, theta: self.Uzdr(r, theta, m, n, Am, Bm, C, mode),
                                                      lambda r, theta: self.Uzdtheta(r, theta, m, n, Am, Bm, C, mode),
                                                      lambda r, theta: self.Uzdr2(r, theta, m, n, Am, Bm, C, mode),
                                                      lambda r, theta: self.Uzdrdtheta(r, theta, m, n, Am, Bm, C, mode),
                                                      lambda r, theta: self.Uzdtheta2(r, theta, m, n, Am, Bm, C, mode), consts)
            return dExdx, dEydx
        dExdx = coeff*kn*partialx2(r, theta, lambda r, theta: self.Uzdr(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdtheta(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdr2(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdrdtheta(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdtheta2(r, theta, m, n, Am, Bm, C, mode), consts)
        dEydx = coeff*kn*partialxy(r, theta, lambda r, theta: self.Uzdr(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdtheta(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdr2(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdrdtheta(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdtheta2(r, theta, m, n, Am, Bm, C, mode), consts)
        return dExdx, dEydx
    
    def dEdy(self, r, theta, m, n, Am=1, Bm=0, C=1, mode='TE', consts=None):
        fctr, kn = self.get_kn(m, n, mode)
        coeff = self.get_coeff(m, n, C, mode)
        if mode == 'TE':
            dExdy = coeff*self.w*partialy2(r, theta, lambda r, theta: self.Uzdr(r, theta, m, n, Am, Bm, C, mode),
                                                     lambda r, theta: self.Uzdtheta(r, theta, m, n, Am, Bm, C, mode),
                                                     lambda r, theta: self.Uzdr2(r, theta, m, n, Am, Bm, C, mode),
                                                     lambda r, theta: self.Uzdrdtheta(r, theta, m, n, Am, Bm, C, mode),
                                                     lambda r, theta: self.Uzdtheta2(r, theta, m, n, Am, Bm, C, mode), consts)
            dEydy = -coeff*self.w*partialxy(r, theta, lambda r, theta: self.Uzdr(r, theta, m, n, Am, Bm, C, mode),
                                                      lambda r, theta: self.Uzdtheta(r, theta, m, n, Am, Bm, C, mode),
                                                      lambda r, theta: self.Uzdr2(r, theta, m, n, Am, Bm, C, mode),
                                                      lambda r, theta: self.Uzdrdtheta(r, theta, m, n, Am, Bm, C, mode),
                                                      lambda r, theta: self.Uzdtheta2(r, theta, m, n, Am, Bm, C, mode), consts)
            return dExdy, dEydy
        dExdy = coeff*kn*partialxy(r, theta, lambda r, theta: self.Uzdr(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdtheta(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdr2(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdrdtheta(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdtheta2(r, theta, m, n, Am, Bm, C, mode), consts)
        dEydy = coeff*kn*partialy2(r, theta, lambda r, theta: self.Uzdr(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdtheta(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdr2(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdrdtheta(r, theta, m, n, Am, Bm, C, mode),
                                             lambda r, theta: self.Uzdtheta2(r, theta, m, n, Am, Bm, C, mode), consts)
        return dExdy, dEydy

    
class wgmode(waveguide):
    def __init__(self, ld=500e-9, a=50e-6, m=1, n=1, Am=1, Bm=0, C=1, mode='TE'):
        super().__init__(ld=ld, a=a)
        self.m = m
        self.n = n
        self.Am = Am
        self.Bm = Bm
        self.C = C
        self.mode = mode
        fctr, kn = super().get_kn(m, n, mode)
        self.fctr = fctr
        self.kn = kn
        self.coeff = super().get_coeff(m, n, C)
        
    def get_kn(self, m, n, mode='TE'):
        return self.fctr, self.kn
    
    def get_coeff(self, m, n, C, mode):
        return self.coeff
    
    def Ex(self, r, theta, consts=None):
        return super().Ex(r, theta, m=self.m, n=self.n, Am=self.Am, Bm=self.Bm, C=self.C, mode=self.mode, consts=consts)
    
    def Ey(self, r, theta, consts=None):
        return super().Ey(r, theta, m=self.m, n=self.n, Am=self.Am, Bm=self.Bm, C=self.C, mode=self.mode, consts=consts)
    
    def dEdx(self, r, theta, consts=None):
        return super().dEdx(r, theta, m=self.m, n=self.n, Am=self.Am, Bm=self.Bm, C=self.C, mode=self.mode, consts=consts)
    
    def dEdy(self, r, theta, consts=None):
        return super().dEdy(r, theta, m=self.m, n=self.n, Am=self.Am, Bm=self.Bm, C=self.C, mode=self.mode, consts=consts)
    
    def get_Es(self, r, theta):
        c, s, zeta, zeta2 = get_consts(r, theta)
        consts = [c, s, zeta, zeta2]
        return self.Ex(r, theta, consts), self.Ey(r, theta, consts), self.dEdx(r, theta, consts), self.dEdy(r, theta, consts)
