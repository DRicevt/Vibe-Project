# Structural dynamics theory

## 1. Introduction

This model uses assumed modes to discretize beam displacement and Lagrange's equation to derive the equations of motion from kinetic energy, strain energy, and external virtual work. It provides the theoretical predictions needed for a future comparison with a physical frequency sweep.

> Source: Notes (2).pdf — PDF Page 111 — Section: "Assumed Modes Method" and "Lagrange Eqn" (displacement expansion and energy-based equations).

## 2. Physical System and Assumptions

**Project definition.** The repository currently has no confirmed specimen, mount, material, excitation, or measurement specifications. The model implements a uniform rectangular cantilever as a candidate. Its inputs are free-span length $L$, width $b$, thickness $h$ in the bending direction, mass density $\rho$, and Young's modulus $E$. Use measured dimensions and documented material properties. Confirm a clamped root, free tip, and a uniform section before using this model for predictions.

**Directly from notes.** The beam kinematics prescribe $u=-z w_{,x}$, where $u$ is axial displacement, and the energy uses axial strain and the transverse velocity. The model uses constant section and material properties, linear transverse bending, and the kinetic energy given in the notes. It is undamped. The optional excitation is a single transverse harmonic point force. Each observation is transverse displacement at a specified station.

> Source: Notes (2).pdf — PDF Page 87 — Section: "Kinematics Assumptions" and "Strain Energy" (beam kinematics and bending energy).
>
> Source: Notes (2).pdf — PDF Page 88 — Section: "Kinetic" and "Virtual Work" (distributed inertia and transverse loads).

## 3. Coordinate Definitions

**Project definition.** The longitudinal coordinate $x$ runs from the clamp at $0$ to the tip at $L$, with $\xi=x/L$. The section coordinate $z$ is measured from the neutral axis in the positive transverse direction. The displacement $w(x,t)$, the force $F(t)$ at $x_f$, and sensor displacements at stations $x_s$ are positive in that same direction. The time is $t$. A dot denotes a time derivative and a comma followed by $x$ denotes a spatial derivative. $\delta$ denotes a virtual variation.

The dimensionless trial functions are $\phi_i$ for $i=1,\ldots,N$, and the generalized coordinates $q_i(t)$ have units of metres. $T$ denotes kinetic energy, $V$ strain energy, $\mathcal L$ their difference, and $Q_i$ the generalized force. $M$ and $K$ denote the mass and stiffness matrices. $\omega_n$ and $f_n$ are natural angular and cyclic frequencies, and $\omega$ and $f$ are the corresponding excitation frequencies. $\mathbf a_n$ is a mass-normalized eigenvector, $\psi_n$ the corresponding spatial mode and $\eta_n$ its modal coordinate.

> Source: Notes (2).pdf — PDF Page 87 — Section: "Kinematics Assumptions" ($x$, $z$, $u$, $w$).
>
> Source: Notes (2).pdf — PDF Page 111 — Section: "Approx. Displacement" (basis and generalized coordinates).

## 4. Boundary Conditions

**Directly from notes.** For the unforced uniform cantilever, the geometric conditions are $w(0,t)=w_{,x}(0,t)=0$. Free-end moment and shear supply the natural conditions $EIw_{,xx}(L,t)=EIw_{,xxx}(L,t)=0$. The unloaded conditions define the trial functions. An applied tip force enters through virtual work even though the trial functions are taken from the unloaded problem, as in the forced example in the notes.

> Source: Notes (2).pdf — PDF Page 91 — Section: "Cantilever Beam" and "B.C.'s" (four unforced boundary conditions).
>
> Source: Notes (2).pdf — PDF Page 114 — Section: "Example" and "Approximate Solution" (tip force and trial functions).

## 5. Assumed Modes Method

**Directly from notes.** Approximate the field by $w(x,t)=\sum_{i=1}^N\phi_i(x)q_i(t)$. The forced beam example recommends cantilever eigenfunctions as admissible functions. Its geometric conditions are enforced for every approximation order.

**Derived from notes.** Set $z_i=\beta_i L$, where $\beta_i$ is the spatial wavenumber from the separated solution. Write $C=\cos z_i$, $S=\sin z_i$, $C_h=\cosh z_i$, and $S_h=\sinh z_i$. The four-term solution on page 91 reduces under the clamp conditions to a linear combination of $\cosh(\beta_i x)-\cos(\beta_i x)$ and $\sinh(\beta_i x)-\sin(\beta_i x)$. Choose the first coefficient as one. Zero tip curvature gives the second coefficient as $-\sigma_i$, with $\sigma_i=(C_h+C)/(S_h+S)$. Thus

$$
\phi_i(x)=\cosh(z_i\xi)-\cos(z_i\xi)-\sigma_i[\sinh(z_i\xi)-\sin(z_i\xi)].
$$

At the root, $\phi_i(0)=1-1=0$ and $\phi_{i,x}(0)=\beta_i[0-\sigma_i(1-1)]=0$. At the tip, $\phi_{i,xx}(L)/\beta_i^2=C_h+C-\sigma_i(S_h+S)=0$. For the shear condition,

$$
\frac{\phi_{i,xxx}(L)}{\beta_i^3}
=S_h-S-\sigma_i(C_h+C)
=\frac{-2(1+C_h C)}{S_h+S}=0.
$$

The last equality uses the characteristic equation $1+C_h C=0$ on page 93. Each trial function therefore satisfies the four unloaded boundary conditions. The numerical model starts with one trial function and allows up to the first three roots listed in the notes. The implementation uses `cantilever_roots` to refine the roots and `basis` to evaluate the shape functions.

> Source: Notes (2).pdf — PDF Page 111 — Section: "Approx. Displacement" (series expansion).
>
> Source: Notes (2).pdf — PDF Pages 91–94 — Section: "General Solution", "B.C.'s", untitled boundary-condition substitutions, "Char Eqn.", "Eigen Functions", and "Solution" (shape reductions and dimensionless roots).
>
> Source: Notes (2).pdf — PDF Page 114 — Section: "Approximate Solution" (admissibility and recommended cantilever functions).

## 6. Kinetic Energy

**Directly from notes.** $T=\frac12\int_0^L\rho A\,w_{,t}^2\,dx$, with uniform area $A=bh$ and mass per unit length $\rho A$.

**Derived from notes.** Since the spatial functions have no time dependence, $w_{,t}=\sum_j\phi_j\dot q_j$. Multiplying the two sums and taking the coordinates outside the spatial integral gives

$$
T=\frac12\sum_i\sum_j\dot q_i\dot q_j\int_0^L\rho A\phi_i\phi_j\,dx.
$$

The integral is $M_{ij}$, evaluated by `integrate_matrices`.

> Source: Notes (2).pdf — PDF Page 88 — Section: "Kinetic" (beam kinetic energy).
>
> Source: Notes (2).pdf — PDF Page 112 — Section: "Example Beam" (substitution and mass integral).

## 7. Potential Energy

**Directly from notes.** The bending strain is $\epsilon_{xx}=-z w_{,xx}$. Integrating the linear elastic strain energy density over the section gives $V=\frac12\int_0^L EI w_{,xx}^2\,dx$, where $I=\int_{-b/2}^{b/2}\int_{-h/2}^{h/2}z^2\,dz\,dy=bh^3/12$ and $y$ runs across the section width.

**Derived from notes.** Differentiate the assumed field twice and multiply the two sums as in the kinetic calculation:

$$
w_{,xx}=\sum_j\phi_{j,xx}q_j,\qquad
V=\frac12\sum_i\sum_j q_i q_j \int_0^L EI\phi_{i,xx}\phi_{j,xx}\,dx.
$$

The integral is $K_{ij}$. `integrate_matrices` converts derivatives in $\xi$ to curvature in $x$ by multiplying by $1/L^2$.

> Source: Notes (2).pdf — PDF Page 87 — Section: "Strain Energy" (rectangular section and curvature energy).
>
> Source: Notes (2).pdf — PDF Page 112 — Section: "Example Beam" (stiffness integral).

## 8. Lagrange's Equation

**Directly from notes.** With $\mathcal L=T-V$ and $\delta W=\sum_i Q_i\,\delta q_i$ for external virtual work, the undamped equation is

$$
\frac{d}{dt}\frac{\partial\mathcal L}{\partial\dot q_i}
 -\frac{\partial\mathcal L}{\partial q_i}=Q_i .
$$

**Derived from notes.** At a point force station, $\delta W=F(t)\delta w(x_f,t)=F(t)\sum_i\phi_i(x_f)\delta q_i$, so $Q_i=F(t)\phi_i(x_f)$. This extends the notes' tip example by evaluating the displacement at the force station. It also follows by concentrating the distributed transverse force's work at that point. The response exporter evaluates this force shape with `basis`.

> Source: Notes (2).pdf — PDF Page 68 — Section: "The lagrange", "Lagrange's Eqn", and "Example" (equation and virtual-work identification).
>
> Source: Notes (2).pdf — PDF Page 88 — Section: "Virtual Work" (external work along the beam).
>
> Source: Notes (2).pdf — PDF Page 116 — Section: "In the end" (tip force projection).

## 9. Equations of Motion

**Derived from notes.** $T$ depends only on $\dot{\mathbf q}$ and $V$ only on $\mathbf q$. For a coordinate $q_i$ the product rule in each quadratic sum gives

$$
\frac{\partial\mathcal L}{\partial\dot q_i}
=\frac12\sum_j(M_{ij}+M_{ji})\dot q_j=\sum_jM_{ij}\dot q_j,\qquad
\frac{\partial\mathcal L}{\partial q_i}
=-\frac12\sum_j(K_{ij}+K_{ji})q_j=-\sum_jK_{ij}q_j .
$$

The mass entries are constant in time. Differentiating the first expression in time and subtracting the second gives $\sum_j(M_{ij}\ddot q_j+K_{ij}q_j)=F(t)\phi_i(x_f)$. The modal solver uses the homogeneous equation and the receptance solver uses the forced equation.

> Source: Notes (2).pdf — PDF Page 111 — Section: "Lagrange Eqn" (variational derivatives).
>
> Source: Notes (2).pdf — PDF Page 112 — Section: "Apply Lagrange's Eqn" (discrete beam equation).

## 10. Matrix Formulation

**Derived from notes.** With $\boldsymbol\phi(x)$ the column of trial functions and $\mathbf q$ the column of generalized coordinates, the component equations give

$$
M\ddot{\mathbf q}+K\mathbf q=\boldsymbol\phi(x_f)F(t),\qquad w(x,t)=\boldsymbol\phi(x)^T\mathbf q(t).
$$

Both matrices are $N\times N$. Their integrands are symmetric under exchanging $i$ and $j$. With $\phi$ dimensionless, $[M_{ij}]=(\mathrm{kg/m})\mathrm m=\mathrm{kg}$ and $[K_{ij}]=(\mathrm{N\,m^2})(\mathrm{m^{-2}})^2\mathrm m=\mathrm{N/m}$. Both terms in the equation of motion have units of force. Mass terms weight displacement products by $\rho bh$, and stiffness terms weight curvature products by $Ebh^3/12$. Mapping quadrature from $\xi$ to $x$ supplies the factor $L$ to both integrals. `integrate_matrices` assembles the matrices and `solve_modes` checks dimensions, symmetry and agreement between 32- and 64-point quadrature.

> Source: Notes (2).pdf — PDF Page 112 — Section: "Example Beam" and "Apply Lagrange's Eqn" (energy matrices and matrix equation).

## 11. Natural Frequency Analysis

**Derived from notes.** Set $F=0$ and substitute $\mathbf q(t)=\mathbf a_n\cos(\omega_n t)$ into the matrix equation. The common time factor yields

$$
(K-\omega_n^2 M)\mathbf a_n=\mathbf 0,\qquad f_n=\omega_n/(2\pi).
$$

`solve_modes` uses a symmetric generalized eigensolver. It checks positive frequencies, the mass and stiffness modal identities, and the independent frequency scale given directly by the uniform beam solution on page 93, $\omega_n=z_n^2\sqrt{EI/(\rho A L^4)}$.

> Source: Notes (2).pdf — PDF Page 116 — Section: "e'val problem" and "Expansion in modal coordinates" (algebraic problem and modal identities).
>
> Source: Notes (2).pdf — PDF Page 93 — Section: "First Few Solutions" (uniform cantilever frequency scale).

## 12. Mode Shape Analysis

**Derived from notes.** Rescale an eigenvector by $1/\sqrt{\mathbf a_n^T M\mathbf a_n}$ so that its mass norm is one. For the resulting eigenvector matrix $\mathcal A$, $\mathcal A^T M\mathcal A=I_N$ and $\mathcal A^T K\mathcal A=\operatorname{diag}(\omega_n^2)$. Substituting $\mathbf q=\mathcal A\boldsymbol\eta$ gives $w(x,t)=\sum_n\psi_n(x)\eta_n(t)$ with $\psi_n(x)=\boldsymbol\phi(x)^T\mathbf a_n$. The exported spatial modes preserve mass normalization ($\mathrm{kg}^{-1/2}$). The plotted shapes are divided by their maximum sampled magnitude and oriented positive at the tip for legibility.

> Source: Notes (2).pdf — PDF Page 116 — Section: "Mass normalize e'vecs" and "Expansion in modal coordinates" (normalization and reconstruction).
>
> Source: Notes (2).pdf — PDF Page 94 — Section: "Solution" (relative mode shape plots).

## 13. Forced Response

**Project definition.** Let $F(t)=F_0\cos\omega t$, $\omega=2\pi f$. A response prediction requires the force station, sensor stations, and sweep grid. Force amplitude $F_0$ is needed to report absolute displacement. The signed response per newton is available without it.

**Derived from notes.** Substitute $\mathbf q=\mathcal A\boldsymbol\eta$, premultiply by $\mathcal A^T$, and use the modal identities to obtain $\ddot\eta_n+\omega_n^2\eta_n=\psi_n(x_f)F_0\cos\omega t$. Use $\eta_n=A_n\cos\omega t+B_n\sin\omega t$. Matching coefficients with zero damping yields $(\omega_n^2-\omega^2)A_n=\psi_n(x_f)F_0$ and $(\omega_n^2-\omega^2)B_n=0$. Off resonance $B_n=0$. Reconstruction gives

$$
w_{\mathrm p}(x_s,t)=F_0 H_s(\omega)\cos\omega t,\qquad
H_s(\omega)=\sum_{n=1}^N\frac{\psi_n(x_s)\psi_n(x_f)}{\omega_n^2-\omega^2}.
$$

$|H_s|$ is displacement receptance magnitude in $\mathrm{m/N}$ and $F_0|H_s|$ is amplitude in metres. Phase lag is $0^\circ$ for positive $H_s$ and $180^\circ$ for negative $H_s$, with undefined phase at zero response. The CLI masks natural-frequency samples for all stations and breaks the plotted curves there. If a resonant mode is excited, a bounded harmonic particular solution does not exist at its natural frequency. A mode with zero force projection cannot create that forced pole, and a sensor on a node does not observe that mode's contribution. The mask conservatively excludes those samples as well. Free vibration set by initial conditions can persist in an undamped system. The calculation gives the harmonic particular response, without predicting the transient or finite experimental peak height.

> Source: Notes (2).pdf — PDF Pages 21–22 — Section: "Harmonic Excitation & Response", "Steady State Response", and "Collect sin & Cos Terms" (ansatz and matching).
>
> Source: Notes (2).pdf — PDF Page 116 — Section: "Expansion in modal coordinates" (force projection and reconstruction).

## 14. Numerical Results

Define the angular frequency scale $\omega_*=\sqrt{EI/(\rho A L^4)}$. The computed dimensionless root results follow from page 93. Values in physical units await specimen inputs.

| Mode | $\omega_n/\omega_*$ | Natural frequency (rad/s) | Natural frequency (Hz) |
|---|---:|---:|---:|
| 1 | 3.516015 | $3.516015\,\omega_*$ | $3.516015\,\omega_* / (2\pi)$ |
| 2 | 22.034492 | $22.034492\,\omega_*$ | $22.034492\,\omega_* / (2\pi)$ |
| 3 | 61.697214 | $61.697214\,\omega_*$ | $61.697214\,\omega_* / (2\pi)$ |

Because the trial functions are the exact free-vibration shapes of the uniform candidate, the shared frequencies agree between orders one, two and three up to numerical roundoff. Increasing order adds represented frequencies and terms to the forced response. The configured run exports the order-by-order table and natural-frequency and mode-shape plots. It exports the harmonic response plot when response inputs are present.

![Dimensionless uniform cantilever reference mode shapes](../figures/reference_mode_shapes.png)

> Source: Notes (2).pdf — PDF Pages 93–94 — Section: "First Few Solutions" and "Solution" (roots, frequency scale and mode shapes).

## 15. Model Limitations

The current model is conditional on the assumed uniform beam and ideal clamp. Confirm the specimen, bending direction and boundary conditions before interpreting the output as a hardware prediction. Attached equipment mass and mount flexibility are outside this implementation. The predicted spectrum is limited to the first three bending modes and the response ignores damping. Compare against transverse displacement at the corresponding station, using measured force amplitude for absolute amplitude comparison. Hardware predictions and validation remain pending.

> Source: Notes (2).pdf — PDF Page 87 — Section: "Kinematics Assumptions" (beam motion).
>
> Source: Notes (2).pdf — PDF Pages 91 and 114 — Section: "Cantilever Beam" and "Example" (clamp and examples of additional attachments).

## 16. Source References

See the [course source index](source_index.md) for the verified PDF pages and handwritten headings.
