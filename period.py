"""Two-parameter tests of the transit time, with no interval guarantees."""
import numpy as np
from scipy.optimize import brentq

CRITICAL = np.sqrt((np.sqrt(17)-1)/4)


def orbit(p, t, n=512):
    if not (0 < t < 1 and (1+t)/(3-t) < p < 1):
        raise ValueError("outside simple-turn region")
    T = 1/np.sqrt((1-p)*(p-t*t))
    u = t*np.cos(np.pi*(np.arange(n)+.5)/n)
    V = 3*p - 1 - p*t*t + 2*(1-p)*u - u*u
    C = (1/T)**2 + (p+u)**2
    W = (1-u)/np.sqrt(V)
    Z = np.mean(W)
    b = T*np.mean((p+u)*W)/Z
    G = np.sqrt(p)*(1-t*t)*np.mean(1/(C*np.sqrt(V)))/(T*Z)
    ratio = Z*Z*(2*b*b-1)/(1+b*b)
    return b, Z, G, ratio


def section(t, b=CRITICAL, n=512):
    # Return one root from a bracket. No uniqueness claim.
    return brentq(lambda p: orbit(p, t, n)[0]-b,
                  (1+t)/(3-t)+1e-9, .99999999, xtol=5e-15)


if __name__ == "__main__":
    print("t  p  (A/A_linear)^2 - 1 at the candidate slope")
    for t in [.01, .03, .1, .2, .35, .5, .6]:
        p = section(t)
        _, _, _, ratio = orbit(p, t)
        p2 = section(t, n=1024)
        if abs(p2-p) > 2e-12:
            raise ArithmeticError("unstable root")
        print(f"{t:.2f} {p:.9f} {ratio-1:.9f}")
