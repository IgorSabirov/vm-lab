"""Distance representation; z=exp(iK), j=r/2=1,...,L/2-1."""
import numpy as np


def distance_matrix(L, kappa, m, eta):
    if L < 12 or L % 4:
        raise ValueError("Distance formula requires L divisible by four and L >= 12")
    z = np.exp(2j * np.pi * m / L)
    g = -1 / (4 * kappa)
    a = 1 / (4 * (1 - kappa))
    b = -1 / (4 * (1 + kappa))
    diagonal = (L - 6) * g + a + b
    end_shift = -2 * g * eta * np.real(z**2)
    hop = g * (1 + z**-4)
    contact = (a - g) * z + (b - g) * eta * z**3
    size = L // 2 - 1
    matrix = np.eye(size, dtype=complex) * diagonal
    matrix[0, 0] += end_shift
    matrix[-1, -1] += end_shift
    j = np.arange(size - 2)
    matrix[j, j + 2] = hop
    matrix[j + 2, j] = hop.conjugate()
    matrix[0, -1] = contact
    matrix[-1, 0] = contact.conjugate()
    return matrix


def kernel_spectrum(L, kappa, m, eta):
    z = np.exp(2j * np.pi * m / L)
    n = L // 4
    g = -1 / (4 * kappa)
    matrix = distance_matrix(L, kappa, m, eta)
    d = matrix[1, 1].real
    c = (matrix[0, 0] - d).real
    u = matrix[0, -1]
    if abs(1 + eta * z**-2) > 1e-10:
        phase = -eta * z**2
        return np.array([d + 2*c + (2/n)*np.real(u*phase**(n-1))])
    # Zero-based even indices correspond to odd j; they include both contact sites.
    odd = np.linalg.eigvalsh(matrix[::2, ::2])
    even = d + 4*g*np.cos(np.pi*np.arange(1, n)/n)
    return np.sort(np.r_[odd, even])
