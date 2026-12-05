# Theory of the motor-driven beam and flange assembly

The test article is the motor-driven main beam, its interior flange hub, and two opposed flange arms with end masses. The motor supplies angular excitation through the shaft coupling. The main beam continues past the hub to a free tip. The supplied screenshots identify the end masses, and the STEP product labels identify the motor, rod mount, rod, flange mount and flange. The CAD establishes this layout. All dimensions and mass properties below are independent symbolic inputs for the future sweep.

> Setup reference: Devon Vib Project.step and the two user-supplied setup images.
>
> Source: Notes (2).pdf — PDF Page 111 — Section: "Assumed Modes Method" (discretization from admissible displacement functions and Lagrange's equation).

## 1. Physical model and coordinates

**Project definition.** Use the undeformed beam axis as global $X$, the flange-arm axis as global $Y$, and the motor shaft as global $Z$. Positive rotation about $Z$ takes $X$ toward $Y$. The sketch is a plan view in the $X$–$Y$ plane.

~~~text
                            tip mass 1
                                 |
                            flange arm 1 (+Y)
                                 |
motor shaft/coupling -------- rigid hub -------- free main-beam tip (+X)
x = 0, prescribed θ(t)       x = a               x = L
                                 |
                            flange arm 2 (−Y)
                                 |
                            tip mass 2
~~~

| Symbol | Definition |
|---|---|
| $L$, $a$ | Main-beam span measured from the shaft and flange hub station, with $0<a<L$ |
| $\ell_j$, $s_j$ | Flange-arm span and outward coordinate from the hub, $0\le s_j\le\ell_j$, $j=1,2$ |
| $\mathbf e_X,\mathbf e_Y$ | Global in-plane unit vectors |
| $\tau_1=+1,\ \tau_2=-1$ | Arm direction sign. Arm axial direction is $\tau_j\mathbf e_Y$ and its positive transverse direction is $-\tau_j\mathbf e_X$ |
| $\mu_b=\rho_b A_b$, $\mu_j=\rho_j A_j$ | Main-beam and arm mass per length in kg/m |
| $D_b=E_b I_b$, $D_j=E_j I_j$ | Member bending rigidity in N·m² about the axis normal to the plane |
| $m_h,J_h$ | Hub mass in kg and centroidal polar mass moment about $Z$ in kg·m² |
| $m_j,J_j$ | End-body mass and centroidal mass moment at arm $j$'s tip. The point-mass idealization sets $J_j=0$ |
| $\theta(t)$ | Prescribed shaft angle in radians relative to a stationary reference angle |

Here $\rho$ is material density, $A$ section area, $E$ Young's modulus and $I$ the section second moment for in-plane bending. These may be supplied as section properties when the sweep is implemented. The arm parameters can differ.

**Confirmed materials.** The main beam is 304 stainless steel. Both flange arms and the mounts are 3D-printed ASA. The sweep still needs numerical section and material properties for the beam, effective mass per length and bending rigidity for each printed arm, and the hub and tip-body mass properties. The motor-side mount and interior hub remain rigid idealizations in this baseline. The tip-mass material remains unspecified.

**Modeling assumptions.** The baseline is planar, undamped, and linearized about a stationary configuration for small shaft angles and small elastic slopes. Each member uses the notes' transverse beam kinematics. Centerline axial extension and distributed rotary inertia are omitted. The shaft coupling and hub transmit rotation rigidly, and the hub and end-body centers are idealized at their respective attachment points. The fixed-position motor shaft prescribes angle. Motor dynamics, coupling compliance, out-of-plane motion and large or sustained spin are outside this model.

> Source: Notes (2).pdf — PDF Pages 87–88 — Section: "Kinematics Assumptions", "Strain Energy", and "Kinetic" (member bending and transverse kinetic energy).
>
> Source: Notes (2).pdf — PDF Page 68 — Section: "Inertial Body" (planar centroidal translation and rotation).

## 2. Compatible displacements and assumed modes

**Directly from notes.** Use $w=\sum_i\phi_i(x)q_i(t)$ for the elastic displacement relative to a kinematically moving root. The notes recommend cantilever eigenfunctions for a mounted beam with attachments. Use the admissible functions from the [cantilever basis derivation](cantilever_reference.md#5-assumed-modes-method), rescaled independently to the main span and each arm span. Begin with one basis function per member, then increase the orders independently as needed.

**Derived from notes and the assembly geometry.** Let $N_b,N_1,N_2$ be the orders, and stack the length-valued coefficients into $\mathbf q=(\mathbf q_b,\mathbf q_1,\mathbf q_2)$ of size $N=N_b+N_1+N_2$. Write $\mathbf B(x)$ for the main-beam basis row padded with zeros in the two arm blocks and $\mathbf C_j(s_j)$ for the arm $j$ basis row padded with zeros in the other blocks. Primes differentiate with respect to the row's spatial coordinate. Define

$$
w_b(x,t)=x\theta+\mathbf B(x)\mathbf q,\qquad
\alpha_h=\theta+\mathbf B'(a)\mathbf q,\qquad
v_j(s_j,t)=s_j\alpha_h+\mathbf C_j(s_j)\mathbf q .
$$

An infinitesimal shaft rotation moves a point at $x$ by $x\theta$ along $+Y$. The hub translates by $w_b(a,t)\mathbf e_Y$ and rotates by the main-beam slope $\alpha_h$. An infinitesimal positive hub rotation moves an arm station by $s_j\alpha_h$ along $-\tau_j\mathbf e_X$. Thus the arm centerline displacement in global coordinates is

$$
\mathbf u_j(s_j,t)=w_b(a,t)\mathbf e_Y-\tau_j v_j(s_j,t)\mathbf e_X .
$$

The hub translation is carried along each arm even though it lies along that arm's axis. The assumed elastic fields omit axial strain, while this common translation contributes to each arm's kinetic energy.

The admissibility checks are explicit. $\mathbf B(0)=\mathbf B'(0)=0$ enforces zero root translation and $w_b'(0)=\theta$. $\mathbf C_j(0)=\mathbf C_j'(0)=0$ gives $\mathbf u_j(0)=w_b(a,t)\mathbf e_Y$ and $v'_j(0)=\alpha_h$. The hub follows the main-beam displacement and slope at $a$. The unloaded cantilever functions also have zero curvature and third derivative at each member tip. Actual arm-tip inertia and the hub's concentrated inertia enter the **weak equations** through kinetic energy. The smooth finite expansion does not impose the corresponding pointwise dynamic shear or moment conditions at the masses, or resolve jumps in internal forces at the hub. Check order sensitivity when these attachments are important.

> Source: Notes (2).pdf — PDF Page 111 — Section: "Approx. Displacement" (series and generalized coordinates).
>
> Source: Notes (2).pdf — PDF Pages 91–94 — Section: "Cantilever Beam", "B.C.'s", and the ensuing characteristic equation and eigenfunctions (unloaded basis and derivatives).
>
> Source: Notes (2).pdf — PDF Pages 114–116 — Section: "Approximate Solution" and the ensuing energy and discrete equations (kinematically admissible trial functions and attachment energy).

## 3. Kinetic and potential energy

**Directly from notes.** Beam kinetic and strain energies are integrals of squared transverse velocity and squared curvature. A planar rigid body has kinetic energy $\frac12m|\dot{\mathbf u}_G|^2+\frac12J_G\dot\alpha^2$ at centroid $G$.

**Derived from notes.** The rotation of arm-end body $j$ is $\alpha_j=v'_j(\ell_j,t)$ under the rigid attachment assumption. Because the two global translation directions are orthogonal, $|\dot{\mathbf u}_j|^2=\dot w_b(a)^2+\dot v_j^2$. Inserting the component fields gives

$$
\begin{aligned}
2T={}&\int_0^L\mu_b\dot w_b^2\,dx
+m_h\dot w_b(a)^2+J_h\dot\alpha_h^2\\
&+\sum_{j=1}^2\left[
\int_0^{\ell_j}\mu_j\big(\dot w_b(a)^2+\dot v_j^2\big)\,ds_j
+m_j\big(\dot w_b(a)^2+\dot v_j(\ell_j)^2\big)
+J_j\dot\alpha_j^2\right].
\end{aligned}
$$

The moving-root terms are linear in their member station, so they have zero curvature. Since $w_b''=\mathbf B''\mathbf q$ and $v_j''=\mathbf C_j''\mathbf q$,

$$
2V=\int_0^L D_b(\mathbf B''\mathbf q)^2\,dx+
\sum_{j=1}^2\int_0^{\ell_j} D_j(\mathbf C_j''\mathbf q)^2\,ds_j .
$$

The mass matrix couples the main beam and flange modes via shared velocity terms. For rigid attachments and these relative coordinates, the curvature integrals put each member's stiffness contribution in its own block.

> Source: Notes (2).pdf — PDF Page 68 — Section: "Inertial Body" (rigid-body energy).
>
> Source: Notes (2).pdf — PDF Pages 87–88 — Section: "Strain Energy" and "Kinetic" (beam energy).
>
> Source: Notes (2).pdf — PDF Pages 112 and 116 — Section: "Example Beam" and untitled attachment kinetic-energy derivation (assumed-function energy products).

## 4. Matrix assembly and Lagrange's equation

**Derived from notes.** Introduce $\mathbf z=(\mathbf q,\theta)$ to collect velocity coefficients. Each row below multiplies $\dot{\mathbf z}$ to give the indicated velocity component. Let $m_c=m_h+\sum_{j=1}^2(\int_0^{\ell_j}\mu_j\,ds_j+m_j)$.

| Velocity | Row $\mathbf r$ | Mass or inertia weight |
|---|---|---|
| Main beam at $x$ | $\mathbf r_b(x)=(\mathbf B(x),x)$ | $\mu_b\,dx$ |
| Hub and carried arm translation along $Y$ | $\mathbf r_h=(\mathbf B(a),a)$ | $m_c$ |
| Hub angular velocity | $\mathbf r_\alpha=(\mathbf B'(a),1)$ | $J_h$ |
| Arm $j$ local transverse velocity | $\mathbf r_j(s_j)=(s_j\mathbf B'(a)+\mathbf C_j(s_j),s_j)$ | $\mu_j\,ds_j$ and $m_j$ at $\ell_j$ |
| Arm $j$ end angular velocity | $\mathbf r_{\alpha j}=(\mathbf B'(a)+\mathbf C'_j(\ell_j),1)$ | $J_j$ |

Expanding each squared velocity as $(\mathbf r\dot{\mathbf z})^2=\dot{\mathbf z}^T\mathbf r^T\mathbf r\dot{\mathbf z}$ gives

$$
\begin{aligned}
\mathcal M={}&\int_0^L\mu_b\mathbf r_b^T\mathbf r_b\,dx
+m_c\mathbf r_h^T\mathbf r_h+J_h\mathbf r_\alpha^T\mathbf r_\alpha\\
&+\sum_{j=1}^2\left(\int_0^{\ell_j}\mu_j\mathbf r_j^T\mathbf r_j\,ds_j
+m_j\mathbf r_j(\ell_j)^T\mathbf r_j(\ell_j)
+J_j\mathbf r_{\alpha j}^T\mathbf r_{\alpha j}\right)
=\begin{bmatrix}M&\mathbf g\\\mathbf g^T&J_\theta\end{bmatrix},\\
K={}&\int_0^L D_b(\mathbf B'')^T\mathbf B''\,dx+
\sum_{j=1}^2\int_0^{\ell_j} D_j(\mathbf C_j'')^T\mathbf C_j''\,ds_j .
\end{aligned}
$$

$M$ and $K$ are symmetric $N\times N$ matrices with units kg and N/m. The $N$-vector $\mathbf g$ has units kg·m with radians dimensionless. $J_\theta$ has units kg·m² and is the structural inertia term associated with prescribed shaft motion. Thus $T=\frac12\dot{\mathbf q}^TM\dot{\mathbf q}+\dot{\mathbf q}^T\mathbf g\,\dot\theta+\frac12J_\theta\dot\theta^2$ and $V=\frac12\mathbf q^TK\mathbf q$.

**Directly from notes.** Use $\mathcal L=T-V$ and $d(\partial\mathcal L/\partial\dot q_i)/dt-\partial\mathcal L/\partial q_i=Q_i$. The shaft angle is already imposed in the displacement field, so vary only $\mathbf q$ at fixed $\theta(t)$. There are no separately applied generalized forces in this model.

**Derived from notes.** The derivatives are $\partial\mathcal L/\partial\dot{\mathbf q}=M\dot{\mathbf q}+\mathbf g\dot\theta$ and $\partial\mathcal L/\partial\mathbf q=-K\mathbf q$. Taking the time derivative at constant properties yields

$$
\boxed{M\ddot{\mathbf q}+K\mathbf q=-\mathbf g\,\ddot\theta .}
$$

The drive couples through angular acceleration and the assembly's inertia. A constant shaft angle creates no elastic forcing in this linearized model.

> Source: Notes (2).pdf — PDF Pages 68 and 111 — Section: "Lagrange's Eqn" and "Lagrange Eqn" (energy derivatives and generalized forces).
>
> Source: Notes (2).pdf — PDF Page 112 — Section: "Example Beam" and "Apply Lagrange's Eqn" (matrix integrals and discrete equation).

## 5. Natural frequencies and assembly mode shapes

**Derived from notes.** Hold the shaft at its reference angle and substitute $\mathbf q=\mathbf a_n\cos(\omega_n t)$ into the homogeneous equation. The common time factor gives

$$
(K-\omega_n^2M)\mathbf a_n=0,\qquad
\mathbf a_n^T M\mathbf a_n=1,\qquad f_n=\omega_n/(2\pi).
$$

The mode field has main-beam displacement $\mathbf B(x)\mathbf a_n\mathbf e_Y$. Arm $j$ has displacement $\mathbf B(a)\mathbf a_n\mathbf e_Y-\tau_j[s_j\mathbf B'(a)+\mathbf C_j(s_j)]\mathbf a_n\mathbf e_X$. These fields show whether a predicted mode is primarily in the beam, in the flanges, or coupled. The isolated member eigenfunctions are a basis. Coupled assembly frequencies follow from the assembled eigenproblem.

> Source: Notes (2).pdf — PDF Page 116 — Section: "e'val problem", "Mass normalize e'vecs", and "Expansion in modal coordinates" (eigenproblem, normalization and reconstruction).

## 6. Harmonic shaft excitation and observable response

**Derived from notes.** Prescribe $\theta(t)=\Theta\cos\omega t$, where $\Theta$ is the shaft-angle amplitude and $\omega$ the excitation angular frequency. Then $-\mathbf g\ddot\theta=\omega^2\mathbf g\Theta\cos\omega t$. Substitute the harmonic particular solution $\mathbf q(t)=\hat{\mathbf q}\cos\omega t$ and match cosine terms:

$$
(K-\omega^2 M)\hat{\mathbf q}=\omega^2\mathbf g\Theta,\qquad
\hat{\mathbf q}=\omega^2\Theta\sum_n
\frac{\mathbf a_n(\mathbf a_n^T\mathbf g)}{\omega_n^2-\omega^2}.
$$

For a main-beam sensor at station $x_s$ measuring along $Y$, the signed displacement amplitude is $x_s\Theta+\mathbf B(x_s)\hat{\mathbf q}$. For a flange sensor on arm $j$ at $s_s$ with in-plane measurement direction given by unit vector $\mathbf d_s$, it is

$$
\mathbf d_s\cdot\left[
(a\Theta+\mathbf B(a)\hat{\mathbf q})\mathbf e_Y
-\tau_j\left(s_s\Theta+(s_s\mathbf B'(a)+\mathbf C_j(s_s))\hat{\mathbf q}\right)\mathbf e_X
\right].
$$

Both include rigid drive motion. Taking the magnitude gives displacement amplitude, and differentiating twice gives the corresponding harmonic acceleration coefficient $-\omega^2$ times the signed displacement amplitude. Divide by $\Theta$ for response per radian of shaft angle. An undamped pole requires nonzero drive participation $\mathbf a_n^T\mathbf g$. Its residue in a sensor channel also depends on the mode's projection onto that sensor. When an excited pole is reached, the model cannot predict a finite steady-state amplitude.

> Source: Notes (2).pdf — PDF Pages 21–22 — Section: "Harmonic Excitation & Response", "Steady State Response", and "Collect sin & Cos Terms" (harmonic ansatz and coefficient matching).
>
> Source: Notes (2).pdf — PDF Page 116 — Section: "Expansion in modal coordinates" (modal force projection and physical reconstruction).

## 7. Inputs and checks for the later sweep

Supply the beam span and hub station, both arm spans, the mass per length and bending rigidity of each member, the hub and end-body mass properties, and the intended sensor locations and directions. A forced-response sweep also needs the frequency grid and either shaft angle amplitude or a request for response per radian. Angle should represent actual shaft motion when comparing against measurements.

The sweep can assemble the integrals from these inputs and compare increasing basis orders for the frequencies and sensor responses of interest. Check root and hub compatibility, matrix symmetry, mass normalization and eigenpair residuals. In the limit with the flange assembly removed and the arm coordinates omitted, fixed-shaft frequencies should recover the [isolated cantilever reference](cantilever_reference.md#11-natural-frequency-analysis). At zero excitation frequency the elastic response vanishes and the measured displacement reduces to the prescribed rigid rotation in this model. No assembly dimensions, numerical predictions, or sweep results are assigned here.

> Source: Notes (2).pdf — PDF Page 93 — Section: "First Few Solutions" (isolated member reference).
>
> Source: Notes (2).pdf — PDF Page 116 — Section: "Expansion in modal coordinates" (modal matrix identities).

See the [course source index](source_index.md) for PDF page and heading details.
