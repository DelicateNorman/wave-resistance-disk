# Scope and cross-checks

## Origin and status

The sharp constant question arose while comparing radial and directional surface loads. On 26 December 2026 we searched the literature for minimum wave resistance of pressure distributions, optimal air-cushion pressures, low-speed asymptotics and cancellation in deep-water wakes. We checked the originals of [Tuck and Lazauskas](https://doi.org/10.21914/anziamj.v43i0.467) and [Benzaquen, Darmon and Raphaël](https://arxiv.org/abs/1404.1699v1). The former treats fixed-speed rectangular optimizations and the latter includes an anisotropic Gaussian example. We found no earlier statement or resolution of this sharp disk limit. A search can miss work, particularly in older naval architecture literature.

A separate scan of Physics Commons on the same day covered the current catalogs and a local archive of issue bodies refreshed with recent posts. Queries included wave resistance, ship waves, Kelvin wakes, Havelock, nonradiating pressures and both source identifiers. No matching question surfaced.

## Verification layers

* **Physical normalization.** We initially considered a lower angular power. Reading equations (1) and (2) in the first paper and working out the radial pole in equation (3.2) of the second gave the same fifth power of the secant. The measure in the real parameter t carries power 3/2 on 1+t².
* **Uniform and integrated costs.** A first derivative estimate alone loses an exponent. The proof uses arbitrary finite order before taking a limit. Smoothing costs a fixed unit of radius. Central reflection preserves nonnegativity and bounds the real Fourier trace by the unsymmetrized supremum.
* **Strip.** The side values alone would not control growth at infinity. Subtracting a harmonic function removes the leading growth. The remaining growth is dominated by a barrier of order strictly between one and two. An independent direct quadrature agrees with the positive series upper bound to 24 decimal places. The series computation rounds up the omitted tail.
* **Positive pressures.** The support proof uses Fourier signs of dilated Chebyshev polynomials. An independent Laurent recurrence gave nonnegative coefficients at four dilations through degree 48. The transverse compact-support limit uses the cosine formula below the threshold by analytic continuation. The tilted sphere supplies the matching radial construction.
* **Independent review.** A second Codex worker checked the strip argument, the norm comparison, the positive filters, the support trimming and the radial result. The numerical certificate was checked separately by the proposing worker.
* **Frequency and spatial tests.** All branch decisions for the cell bounds are integer comparisons. We include the infinite tail, the cells meeting each threshold, the reflected directions and the angular margin. Floor errors stay uniformly bounded because the number of filters is fixed. Trimming changes Fourier amplitudes by at most the removed mass before division by the remaining probability.
* **Fault injection.** The default checker rejects a Boolean index, reverse ordering, missing transverse factors, deletion of longitudinal row 20 and doubled lengths. The last case preserves spectral attenuation but violates support control. The sampled independent diagnostic keeps later Chebyshev lobes and evaluates the actual moment at scale 12000.

## Limits

The pressure can change with footprint radius. There is no minimum length scale or uniform regularity budget. Dimensional extrapolation outside linear inviscid gravity-wave theory would require other loss mechanisms and model errors. Neither optimality of the chosen filters nor an exact finite-radius minimizer is asserted. A solution needs a matching asymptotic argument for every admissible pressure.
