"""Independent radial quadrature and a dense Haar experiment with full output checks."""

import numpy as np
from scipy.integrate import quad
from scipy.special import i0e, i1e
from scipy.stats import unitary_group
from verify import stats, correct, signs


def radial(t):
    # Shifted Gaussian with x=radius, angular integration done separately.
    def integ(f):
        return quad(
            lambda x: 2 * x * np.exp(-((x - t) ** 2)) * f(x),
            0,
            t + 12,
            epsabs=1e-12,
            epsrel=1e-12,
        )[0]

    def mass(x):
        return i0e(2 * t * x)

    def moment(x):
        return i1e(2 * t * x)

    radius = integ(lambda x: x * mass(x))
    m = integ(lambda x: (x + radius) * moment(x)) / 2
    # Re[P conjugate(g)] by conditioning on radius of the first shifted number.
    b = integ(lambda x: (x + radius) * (x * mass(x) - t * moment(x))) / 2
    energy = integ(lambda x: (x * x + 2 * radius * x + 1 + t * t) * mass(x)) / 4
    return np.array([m, b, energy])


def require(test, why):
    if not test:
        raise ValueError(why)


def check(U, pair, data, bound):
    require(len(data) == len(U) == 4, "settings")
    require(np.linalg.norm(pair.conj().T @ pair - np.eye(2)) < 1e-10, "inputs")
    d = []
    for u, y in zip(U, data, strict=True):
        require(np.linalg.norm(u @ pair - y) < 1e-10, "outputs")
        # From probabilities, rather than direct subtraction of amplitudes.
        probabilities = abs(y) ** 2
        d.append(np.sqrt(max(0, 2 - 2 * np.sqrt(probabilities.prod(axis=1)).sum())))
    require(max(d) <= bound, "distance")
    return max(d)


def dense(n, R):
    rng = np.random.default_rng(734)
    U = unitary_group.rvs(dim=n, size=4, random_state=rng)
    require(
        max(np.linalg.norm(u.conj().T @ u - np.eye(n)) for u in U) < 1e-10, "unitary"
    )
    x = np.ones(n, complex) / np.sqrt(n)
    y = U[0] @ x
    y -= x * np.vdot(x, y)
    basis = np.column_stack((x, y / np.linalg.norm(y)))
    new = [np.sqrt(n) * (u @ basis) for u in U]
    sources = [v[:, 0] for v in new]
    old = [np.zeros((n, 2), complex) for _ in range(4)]
    total = basis.copy()

    for q in range(R):
        inc = [np.zeros_like(y) for y in new]
        for j in range(4):
            prev = old[j]
            old[j] = correct(prev, new[j], signs(sources[(j + 1) % 4], q))
            wish = old[j] - prev - new[j]
            raw = U[j].conj().T @ wish
            raw -= basis @ (basis.conj().T @ raw)
            # Explicit modified Gram-Schmidt, no coupling variables.
            first = raw[:, 0] / np.linalg.norm(raw[:, 0])
            second = raw[:, 1] - first * np.vdot(first, raw[:, 1])
            pair = np.column_stack([first, second / np.linalg.norm(second)])
            basis = np.column_stack([basis, pair])
            total += pair / np.sqrt(3)
            for k in range(4):
                if k != j:
                    inc[k] += np.sqrt(n / 3) * (U[k] @ pair)
        new = inc
        T = total / np.sqrt(1 + 4 * (q + 1) / 3)
        out = [u @ T for u in U]
        worst = check(U, T, out, 2.0)
        print(n, q + 1, "max amplitude distance %.7f" % worst)
    return U, T, out, worst


if __name__ == "__main__":
    for t in [0, 0.25, 1.0, 2.0, 4.0, 8.0, 17.0]:
        vals = radial(t)
        err = max(abs(vals - stats(t)))
        m, b, E = vals
        print(
            t,
            "quadrature discrepancy %.3g energy ratio %.9f"
            % (err, (E - m * m) / (b * b)),
        )
        require(err < 1e-9 and E - m * m <= 4 * b * b / 3 + 1e-9, "radial check")
    U, p, o, d = dense(512, 9)
    for x, outs, claim, reason in [
        (p, o[:3], 2.0, "settings"),
        (p[:, [1, 1]], o, 2.0, "inputs"),
        (p, [o[0][:, ::-1], *o[1:]], 2.0, "outputs"),
        (p, o, 0.8 * d, "distance"),
    ]:
        try:
            check(U, x, outs, claim)
        except ValueError as e:
            require(str(e) == reason, "unexpected rejection")
            print("rejected", reason)
        else:
            raise ArithmeticError("invalid witness accepted")
