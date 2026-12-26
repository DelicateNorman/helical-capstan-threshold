"""Enclose a strict finite-amplitude improvement below linear onset."""
from fractions import Fraction
from pathlib import Path
from flint import acb, arb, ctx
import json
import sys

ctx.prec = 130


def rational(s):
    if type(s) is not str:
        raise ValueError("expected rational string")
    n = Fraction(s)
    return arb(n.numerator)/n.denominator


def gain(b, A, coeff):
    """Coefficients multiply cos(k*pi*x), k starting at 1."""
    if not (b > 0 and A > 0):
        raise ValueError("require positive slope and wrap parameter")
    r = (2*b*b-1)/(1+b*b)
    if not (r > 0 and r*A*A < arb.pi()**2):
        raise ValueError("not in the specified stable regime")
    d = [(k*arb.pi(), a) for k, a in enumerate(coeff, 1)]
    if not sum(t*abs(a) for t, a in d) < A:
        raise ValueError("global feasibility check failed")

    def integrand(x, analytic):
        z = b + sum(a*(t*x).cos() for t, a in d)
        dz = -sum(t*a*(t*x).sin() for t, a in d)
        h = 1+z*z
        disc = h-(dz/A)**2
        if not (h.real > 0 and disc.real > 0):
            return acb("nan")
        return disc.sqrt()/h

    value = acb.integral(integrand, 0, 1, abs_tol=arb(2)**-70,
                         rel_tol=arb(2)**-70)
    return value.real - 1/(1+b*b).sqrt()


def check(cert):
    try:
        if type(cert) is not dict or set(cert) != {"b", "A", "modes", "lower_gain"}:
            return False
        if type(cert["modes"]) is not list or not 1 <= len(cert["modes"]) <= 30:
            return False
        b, A, lo = [rational(cert[k]) for k in ["b", "A", "lower_gain"]]
        return bool(lo > 0 and gain(b, A, list(map(rational, cert["modes"]))) > lo)
    except (ValueError, ZeroDivisionError, OverflowError):
        return False


def unique(pairs):
    d = dict(pairs)
    if len(d) != len(pairs):
        raise ValueError("duplicate field")
    return d


if __name__ == "__main__":
    if len(sys.argv) > 2:
        raise SystemExit("usage: python3 verify.py [witness.json]")
    path = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).with_name("witness.json")
    cert = json.loads(path.read_text(), object_pairs_hook=unique)
    if not check(cert):
        raise SystemExit("rejected")
    print("Verified lower bound", cert["lower_gain"], "below linear onset")
    bad = [None, {}, cert | {"bad": 1}, cert | {"modes": []},
           cert | {"b": True}, cert | {"lower_gain": "1"},
           cert | {"A": "0"}, cert | {"b": "-1"},
           cert | {"modes": ["10"]}, cert | {"modes": ["0"]}]
    if any(check(c) for c in bad):
        raise ArithmeticError("accepted a negative control")
    print(len(bad), "negative controls rejected")
