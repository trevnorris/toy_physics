"""Shared one-dimensional wall profiles, regulator functions and normal operators."""
from math import ceil, comb, log, sqrt

import numpy as np
from scipy.linalg import circulant
from scipy.special import exp1, kv, xlogy

REGULATORS = ("PV2", "PV3", "G")
CUTOFFS = (0.5, 1., 2.)
MOMENTS = {"PV2": log(4), "PV3": log(64/27), "G": 1., "sharp": 1.}


def spectral_weight(z, reg, vacuum=False):
    """Dimensionless F or V, with large-mass binomial cancellations done analytically."""
    z = np.asarray(z, dtype=float)
    if np.any(z < 0):
        raise ValueError("negative squared mass")
    if reg == "G":
        order = 2 if vacuum else 1
        root = np.sqrt(np.where(z == 0, 1., z))
        return np.where(z == 0, 1., 2*root**order*kv(order, 2*root))
    if reg == "sharp" and not vacuum:
        return np.exp(-z)-z*exp1(np.where(z == 0, 1., z))
    n = {"PV2": 2, "PV3": 3}[reg]
    if vacuum and n < 3:
        raise ValueError("unsubtracted vacuum PV2 volume integral")
    weights = [(-1)**j*comb(n, j) for j in range(n+1)]
    small = np.minimum(z, 24.)
    p = 2 if vacuum else 1
    low = sum(b*xlogy((small+j)**p, small+j) for j,b in enumerate(weights))
    if vacuum:
        low *= -0.5
    large = np.maximum(z, 24.)
    high = np.zeros_like(large)
    for k in range(24, n-1, -1):
        moment = sum(b*j**k for j,b in enumerate(weights))
        coefficient = (-1)**k/(k*(k-1))
        if vacuum:
            coefficient /= k-2
        high = high/large + coefficient*moment
    return np.where(z <= 24, low, high/large**(n-p))


def normal_grid(length, sites):
    return (np.arange(sites)-sites//2)*length/sites


def tangent_window(w, length, width):
    z = np.arcsinh(3.)*np.tan(np.pi*w/length)/np.tan(np.pi*width/(2*length))
    return 1/(1+(np.sinh(np.clip(z,-60,60))/3)**2)


def dsg(w, length, mass, eps):
    rate = mass*sqrt(1+eps/4)
    amp = sqrt(eps/(4+eps))
    y = amp*np.sinh(rate*w)
    window = 1/(1+y**2)
    potential = mass**2*(1-8*y**2*window**2+eps/4*(1-2*window))
    def translation(x):
        sech = 1/np.cosh(rate*x)
        return 4*amp*rate*sech/(sech**2+amp**2*np.tanh(rate*x)**2)
    images = ceil(-log(1e-19)/(rate*length))
    profile = sum(translation(w+j*length) for j in range(-images,images+1))
    return window, potential, profile


def factored_potential(profile, spacing):
    return ((np.roll(profile,1)+np.roll(profile,-1))/profile-2)/spacing**2


def kinetic(sites, length, fourier):
    k = 2*np.pi*np.fft.fftfreq(sites, length/sites)
    values = k**2 if fourier else (2*np.sin(k*length/(2*sites))/(length/sites))**2
    return circulant(np.fft.ifft(values).real), values

