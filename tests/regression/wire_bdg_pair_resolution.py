"""Manual two-pole control for test 148. All energies are in eV."""

from math import pi, sqrt

# At 5.6 T, mu = 0.6492 eV, kz = 0. ZHEEV full gap and the independent
# PARDISO section trace from c3dc4f5, ordered from -1 to +1 meV.
A = 6.5633261976475208e-5 / 2
TRACE = (
    67.0186772, 102.001973, 176.945567, 384.427506, 1337.80465,
    5750.50519,
    1337.80465, 384.427506, 176.945567, 102.001973, 67.0186772,
)


def pair(energy, eta):
    return sum(eta / (pi * ((energy - pole)**2 + eta**2)) for pole in (-A, A))


def main():
    critical = sqrt(3) * A
    print(f"critical eta = {critical * 1e6:.6f} ueV")
    grid = [i * 2e-4 for i in range(-5, 6)]
    for eta, split in [(1e-4, False), (1e-5, True)]:
        # Compare the curvature criterion with direct sampling at the poles.
        # The latter only distinguishes these two cases, not all widths.
        zero = pair(0, eta)
        at_pole = pair(A, eta)
        if (eta < critical) != split or (at_pole > zero) != split:
            raise ValueError("unexpected resolution for this width")
        if any(pair(e, eta) >= zero for e in grid if e):
            raise ValueError("expected a sampled central maximum")
        print(f"eta = {eta * 1e6:g} ueV, split = {split}, "
              f"L(0) = {zero:.3f}, L(a) = {at_pole:.3f} /eV")

    residual = [y - pair(e, 1e-4) for e, y in zip(grid, TRACE, strict=True)]
    if not all(r > 0 for r in residual):
        raise ValueError("pair exceeds or exhausts the section trace")
    print(f"11 residuals in [{min(residual):.4f}, {max(residual):.4f}] /eV, "
          f"pair fraction at zero = {1 - residual[5] / TRACE[5]:.6%}")


if __name__ == "__main__":
    main()
