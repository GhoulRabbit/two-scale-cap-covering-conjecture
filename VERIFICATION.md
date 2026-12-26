# Arithmetic and geometric checks

Run `node checks.cjs` in this directory. The recorded output in `results.json` was generated with Node.js 24.22.3 and the standard library. The first part makes 12,973 exact checks using rational arithmetic. These cover the balances in Sections 3, 4 and 7 for dimensions 2 through 256 where applicable, the strict inequalities used to sum dyadic classes and a finite set of triangular counts in dimension four.

The second part integrates the intersection of the two test caps in Section 7 at opposite axial directions. Write p=b+δz, σ=(d−2)/2 and y=(p+u₁+z)/w. Up to one common constant, the transverse disk volume times the change of variables gives density

    y^σ (2b+2δz−wy)^σ dz dy.

The fine test uses 0≤y≤1 and 0≤z≤U(1−y). The coarse test adds (3+δ+κh/R²)z≤κh/R−3b+wy. The program integrates in the two orders, once using an analytic primitive in z and once by direct quadrature of the transverse disks at given z. It splits the ranges at the change of active constraint. The two orders have different Gauss–Legendre rules and substitutions.

The finite examples use d from 4 to 8, h equal to 2⁻⁸⁰ or 2⁻¹⁰⁸, b=h/2¹⁸, κ=2⁻¹⁰ and w=b/4096. They use a small fixed prefactor 10⁻⁵ on the angular parameter δ to keep the circular sector narrow at finite h. The fractions refer to the overlap divided by the fine test volume. The comparison scales are (h/(RU))^(d/2) for d=4 and (h/U)^(d/2) δ^(-σ) for d≥5, with R fixed for the latter cases. The maximum relative discrepancy of the two evaluations of the volumes was below 2×10⁻¹⁴. It measures their agreement and is not a certified error bound.

The proofs of the geometric estimates and the asymptotic theorem are analytical. These checks cover the listed calculations. No part of the manuscript is claimed as a proof-assistant formalization.
