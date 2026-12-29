# Analytic and computational checks

## Physical model and source status

Konyukhov and Shala, doi:10.1002/nme.6861, Eqs. (8)–(11), give a static force ratio for a prescribed curve. The formula reduces to the one used here when the two friction coefficients coincide. Their cylindrical example treats a helix. Remark 4 describes a different experiment involving lateral motion outside static equilibrium. We optimize over paths in static equilibrium and allow the length assigned to the contact arc to vary. The dimensionless wrap parameter A can exceed 2π because it includes the friction coefficient. The azimuthal angle itself is strictly less than a revolution.

We checked related literature on the Euler–Eytelwein equation, winding, geodesic curvature and the role of dragging friction. Commons searches included the term capstan, the authors, the contact law and combinations of friction, winding, ropes and cylinders. We found no resolution of the stated global-optimality question as of 26 December 2026. This is a newly formulated question. The search may miss earlier work.

Konyukhov (2015), Section 7.1.1, Theorem 7.3, p. 419 gives a geodesic maximization statement. The angle derivative in (98)–(100) keeps curvature and line element fixed. Changing the winding at fixed rise and azimuth changes those quantities as well. The helix is the unique shortest path here, by strict Jensen applied to the length integrand. It need not maximize the tension ratio. For (95)–(96) we use the closed static Coulomb disk including limiting friction. Our four-mode competitor has spare lateral capacity everywhere. Reducing its positive tangential bound uniformly by a sufficiently small fraction preserves its strict advantage even if strict inequalities are required.

## Analytical review

* Direct differentiation on the cylinder gives normal curvature magnitude cos²(beta)/R. The lateral term uses the change in the tangent angle on unrolling the surface. Integrating the local friction disk bound yields a log ratio, and the common scale factor is the product of wrap angle and coefficient of friction.
* A shift in q enforces the mean when varying its derivative. Perturbing z instead preserves the mean directly. The uniform local estimate remains valid for paths approaching the friction boundary. A strict inequality at the linear threshold persists for slightly smaller wrap parameters by continuity.
* For the global comparison, the two components of the complex trial vanish at opposite ends. The spectral gap uses the removal of both the mean and first cosine mode. In the fourth-order calculation, the second harmonic matters even though it does not affect the linear instability.
* The Hamiltonian derivation uses concavity before differentiating the payoff. It requires no prior assumption excluding saturated slopes. A trajectory crossing zero slope would have a chord below the graph at zero. The two-parameter integral retains the scale factor T in the mean and its reciprocal in the objective.
* A separate Codex review checked the static normalization, mixed-boundary inequality, cubic cancellation, spectral gap, amplitude variables, endpoint algebra, transit time and both directions of the proposed test. This is an internal mathematical review using the same model family.

## Reproducibility and limits

The cosine witness has mean 0.85 and a derivative of magnitude at most 1.12π. The interval test checks the strict gain and the linear stability condition, using the positive real branch on real inputs. The direct three-dimensional calculation recovers a gain of about 0.000072325794 by a different route. Changing the input to zero modes or excessive slopes, or inflating the claimed gain, is rejected.

The exploratory constrained Fourier search could generate infeasible iterates and numerical overflow, so no optimization result is relied on. All four coefficients used in the proof are specified rationally and checked from scratch. Independent symbolic integration checks the fourth order identity. Five separate Hamiltonian integrations compare terminal slope, terminal momentum, mean and payoff. The period samples at the proposed cutoff use two quadrature resolutions. These are numerical diagnostics with no uniform bounds, particularly near a double turn where the time singularity changes. The validated checker does not establish the universal conjecture or check the analytical proof.
