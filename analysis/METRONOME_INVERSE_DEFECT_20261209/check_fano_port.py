"""Audit the normalized C-port response of a lossless J coupled to a lossy C."""
import numpy as np


def response(z, ec, ej, kappa, g):
    if g == 0:
        return 1 / (z - ec + 1j * kappa)
    return (z - ej) / ((z - ec + 1j * kappa) * (z - ej) - abs(g)**2)


def main():
    ec, ej, kappa = 1.0, 0.0, 0.3
    grid = np.linspace(-2, 3, 2001)
    print("g     width_C     width_J     splitting    peak_height")
    for magnitude in (0., .2, .5, 1.):
        g = magnitude * np.exp(.73j)
        heff = np.array([[ec - 1j*kappa, g], [g.conjugate(), ej]])
        poles = np.linalg.eigvals(heff)
        width_j, width_c = np.sort(-2 * poles.imag)
        np.testing.assert_allclose(width_j + width_c, 2*kappa)
        np.testing.assert_allclose(response(grid, ec, ej, kappa, g),
                                   response(grid, ec, ej, kappa, magnitude))
        if magnitude == 0:
            assert width_j == 0 and response(ej, ec, ej, kappa, g) != 0
            print(f"{magnitude:.1f}   {width_c:.8f}  {abs(width_j):.8f}  single peak  {1/kappa:.8f}")
            continue

        assert width_j > 0
        # The two maxima are the real eigenvalues of the lossless Hermitian block.
        peaks = np.linalg.eigvalsh(heff + 1j*np.diag([kappa, 0]))
        amplitudes = response(peaks, ec, ej, kappa, g)
        np.testing.assert_allclose(amplitudes, np.full(2, 1/(1j*kappa)))
        np.testing.assert_allclose(peaks.sum() - ej, ec)
        np.testing.assert_allclose((ej-peaks[0])*(peaks[1]-ej), magnitude**2)
        for z in [*peaks, ej, .123]:
            c, j = np.linalg.solve(z*np.eye(2)-heff, [1, 0])
            np.testing.assert_allclose(c, response(z, ec, ej, kappa, g), atol=1e-12)
            if z == ej:
                np.testing.assert_allclose(g*j, -1.)
            else:
                inverse_difference = 1/response(z, ec, ej, kappa, 0) - 1/c
                np.testing.assert_allclose(inverse_difference, magnitude**2/(z-ej))
        print(f"{magnitude:.1f}   {width_c:.8f}  {width_j:.8f}  "
              f"{peaks[1]-peaks[0]:.8f}   {abs(amplitudes[0]):.8f}")

    for g in (.2, .5):
        h = .000125
        slip = np.angle(response(ej+h, ec, ej, kappa, g) /
                        response(ej-h, ec, ej, kappa, g))
        np.testing.assert_allclose(slip, -np.pi+2*kappa*h/g**2, atol=1e-7, rtol=0)
        print(f"g={g}, window={2*h}, phase difference/pi={slip/np.pi:.8f}")
    print("PASS")


if __name__ == "__main__":
    main()
