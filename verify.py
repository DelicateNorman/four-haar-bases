"""Finite diagnostics for the four-basis construction; not a proof of the limit."""

import numpy as np
from scipy.special import i0e, i1e


def stats(t):
    u = t * t / 2
    f = i0e(u)
    g = i1e(u)
    v = np.sqrt(np.pi) / 2
    R = v * ((1 + t * t) * f + t * t * g)
    grad = v * t * (f + g)
    b = 0.5 + 0.5 * v * f * R
    m = 0.5 * (t + R * grad)
    E = (1 + t * t + R**2) / 2
    return m, b, E


def phase(x):
    return np.divide(x, abs(x), out=np.ones_like(x), where=(x != 0))


def correct(a, z, sgn):
    A = abs(a[:, 0])
    low = 0 * A
    high = 3 * A
    for _ in range(37):
        t = (low + high) / 2
        mu, b, E = stats(t)
        small = mu < b * A
        low = np.where(small, t, low)
        high = np.where(small, high, t)
    t = (low + high) / 2
    mu, b, E = stats(t)
    frac = (A * A + 4 / 3) * b * b / E - 1
    if frac.min() < -2e-9:
        raise ArithmeticError("negative padding")
    x = t[:, None] * phase(a) + z
    P = phase(x) * abs(x).mean(axis=1, keepdims=True)
    return P * ((1 + sgn * np.sqrt(frac.clip(0))) / b)[:, None]


def gauss(rng, n):
    return (rng.normal(size=(n, 2)) + 1j * rng.normal(size=(n, 2))) / np.sqrt(2)


def basis(z):
    q, r = np.linalg.qr(z, mode="reduced")
    if np.min(abs(r.diagonal())) < 1e-9:
        raise ArithmeticError("rank")
    return q * phase(r.diagonal())


def signs(first, epoch):
    x = (np.angle(first) / (2 * np.pi)) % 1
    return 1 - 2 * (np.floor((2 ** (epoch + 1)) * x) % 2)


def amplitude(u):
    return np.linalg.norm(abs(u[:, 0]) - abs(u[:, 1]))


def coupled(n, R, seed):
    if n < 2 + 8 * R:
        raise ValueError("too few input directions")
    rng = np.random.default_rng(seed)
    new = [gauss(rng, n) for _ in range(4)]
    sign_sources = [z[:, 0].copy() for z in new]
    known = [basis(v) for v in new]
    old = [np.zeros((n, 2), complex) for j in range(4)]
    actual = [q.copy() for q in known]
    errors = []
    gram = []
    mismatch = []
    for epoch in range(R):
        incoming = [np.zeros_like(v) for v in actual]
        for j in range(4):
            prev = old[j]
            old[j] = correct(prev, new[j], signs(sign_sources[(j + 1) % 4], epoch))
            target = old[j] - prev - new[j]
            for i in range(4):
                z = target if i == j else gauss(rng, n)
                Q = known[i]
                q = basis(z - Q @ (Q.conj().T @ z))
                known[i] = np.column_stack([Q, q])
                if i != j:
                    incoming[i] += z / np.sqrt(3)
                actual[i] += q / np.sqrt(3)
        new = incoming
        norm = np.sqrt(1 + 4 * (epoch + 1) / 3)
        gram.append(
            max(np.linalg.norm(u.conj().T @ u / norm**2 - np.eye(2)) for u in actual)
        )
        errors.append(max(amplitude(u) for u in actual) / norm)
        mismatch.append(
            max(
                np.linalg.norm(actual[i] - (old[i] + new[i]) / np.sqrt(n))
                for i in range(4)
            )
            / norm
        )
    if max(gram) > 1e-10:
        raise ArithmeticError("Gram matrix")
    return np.array(errors), max(gram), np.array(mismatch)


def sample():
    n = 60000
    rng = np.random.default_rng(51)
    a = np.zeros((n, 2), complex)
    for epoch in range(5):
        z = gauss(rng, n)
        y = correct(a, z, rng.choice([-1, 1], n))
        r = y - a - z
        gram = r.conj().T @ r / n
        dist = np.max(abs(gram - np.eye(2) / 3))
        cross = np.max(abs(r.conj().T @ z / n))
        print(
            "scalar round", epoch + 1, "Gram deviation %.6f cross %.6f" % (dist, cross)
        )
        if max(cross, dist) > 0.02 or amplitude(y) > 1e-10:
            raise ArithmeticError("scalar moment diagnostic")
        a = y


if __name__ == "__main__":
    sample()
    for n in (512, 2048, 8192, 32768):
        e, g, d = coupled(n, 9, 781)
        print(n, "worst Gram error %.3g" % g, "max output distances", e.round(5))
        print(n, "coupling errors", d.round(5))
