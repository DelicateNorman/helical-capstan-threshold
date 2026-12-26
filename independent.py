"""Cross-check the witness by spatial geometry and the orbit by an ODE."""
import numpy as np
from scipy.integrate import solve_ivp, quad
import sympy as s
from period import orbit


def witness():
    # Unit radius and a 6.17-radian wrap, mu = 1.
    A, b = 6.17, .85
    amp = np.array([.50, .18, .06, .02])
    freq = np.arange(1, 5)*np.pi/A
    def rate(theta):
        z = b + amp @ np.cos(freq*theta)
        slope = -(amp*freq) @ np.sin(freq*theta)
        n = np.array([np.cos(theta), np.sin(theta), 0.])
        v = np.array([-n[1], n[0], z])
        a = np.array([-n[0], -n[1], slope])
        speed = np.linalg.norm(v)
        tangent = v/speed
        curvature = (a-tangent*(a @ tangent))/speed**2
        pressure = -(curvature @ n)
        lateral = curvature @ np.cross(tangent, n)
        return speed*np.sqrt(pressure**2-lateral**2)
    diff = quad(rate, 0., A, epsabs=5e-13, epsrel=5e-13)[0]/A - 1/np.hypot(1, b)
    if not 72e-6 < diff < 73e-6:
        raise ArithmeticError("geometry")
    print(f"Spatial-curve gain {diff:.12f}")


def check_orbits():
    for p, t in [(.45, .1), (.6, .28), (.78, .4), (.88, .7), (.96, .9)]:
        b, Z, G, _ = orbit(p, t)
        T = 1/np.sqrt((1-p)*(p-t*t))
        a, d = T*(p-t), T*(p+t)
        lam = (1/np.hypot(1, d)-1/np.hypot(1, a))/(d-a)
        def field(sigma, state):
            q, v, _, _ = state
            g = 1/np.cosh(q)
            base = np.hypot(g, v)
            return [v/base, g*g*np.tanh(q)/base + lam/g, np.sinh(q), g*g/base]
        A = np.pi*Z
        sol = solve_ivp(field, (0., A), [np.arcsinh(a), 0., 0., 0.],
                        method="DOP853", rtol=2e-13, atol=2e-14)
        end = np.array([np.arcsinh(d), 0., b*A, G*A])
        if not sol.success or np.max(np.abs(sol.y[:, -1]-end)/(1+np.abs(end))) > 5e-10:
            raise ArithmeticError("period reduction")
    print("Five Hamiltonian integrations passed")


def quartic():
    # Form the fourth order coefficient directly from powers and moments.
    c, h, e, x = s.symbols("c h e x")
    r = 3*c**2-1
    w = e*x + h*e**2*(2*x**2-1)
    grad2 = (1-x**2)*s.diff(w, x)**2
    total = 0
    for j in range(3):
        for i in range(5-2*j):
            mult = s.binomial(s.Rational(1, 2), j)*(-r)**j
            mult *= s.binomial(-j-s.Rational(1, 2), i)
            f = s.Poly(grad2**j * (2*c*w + w**2)**i, e, x)
            for (a, k), coef in f.terms():
                if a == 4 and k % 2 == 0:
                    total += coef*mult*s.binomial(k, k//2)/2**k
    target = 3*c**2*(c**4-5*c**2+2)/(16*r) - 3*r/4*(h-c**3/r)**2
    if s.cancel(total-target) != 0:
        raise ArithmeticError("quartic coefficient")
    print("Fourth order identity passed")


if __name__ == "__main__":
    witness()
    check_orbits()
    quartic()
