ALIVE (stronger than the model case): RSD holds on every tested pair in both implementations (numerical, 0 failures), and an elementary proof of RSD for every pair whose edge lines meet, in every convex polygon, was found (Lemma U below, status proposed). With the cone lemma E2 for parallel pairs this gives a proposed proof of Huang's Conjecture 1.5 for all convex polygons. Not reviewed at the time of writing; it needed independent review and a priority re-check of Lemma U.

# Lab notes, plan P2, run 1 (2026-11-28): strict descent for convex polygons

Status words: **numerical** means floating-point or finite evidence; **proposed** means written but not yet reviewed; **certified** means a rigorous computation reproduced by an independent second implementation. Every survey number is floating point (**numerical**). The algebraic identities are checked exactly with sympy; that is one implementation, so the steps that use them are **proposed**, not certified. No step has been reviewed. No priority or novelty is claimed: the priority re-check of 2026-11-28 covered the conjecture, not Lemma U, which is a general statement about logarithmic potentials of measures in a wedge and might be classical.

## 0. Summary

| # | Item | Status |
| --- | --- | --- |
| 1 | **Lemma U** (unimodality on circles about the apex): for any finite positive measure supported in a closed wedge $W$ of opening $\delta<\pi$, its logarithmic potential, restricted to any circle about the apex, is strictly unimodal on the arc outside $W$. Proof: the kernel inequality of §3. | proposed (sanity checks numerical: 0 failures on 4,800 circles for random atomic measures; kernel inequality checked on a grid; algebra exact) |
| 2 | **Theorem A** (RSD, hence strict descent, for every pair with intersecting lines, every convex polygon). Corollary of Lemma U. | proposed |
| 3 | **E2** (cone lemma), clean statement and proof; covers every pair with $\delta\le\pi/2$, including parallel pairs. | proposed |
| 4 | **E3** (chord lemma), clean statement and proof. | proposed |
| 5 | **Corollary B**: every convex polygon satisfies Definition 1.3 (Conjecture 1.5). Theorem A plus E2 (parallel pairs). | proposed |
| 6 | Model case asked for (obtuse vertex of a triangle and of a parallelogram): closed, as a special case of Theorem A. A second, independent route through $\psi=\arg H$ and a curvature criterion (§5) was also worked out; it reduces to the same unimodality and gives an independent geometric reading. | proposed |
| 7 | Decisive test: RSD with the distance between the nodal arcs as margin, two implementations, all P1 strata plus triangles, parallelograms and extreme $(\beta,\theta)$ quadrilaterals (§6) | numerical: 10,408 pairs with δ > π/2 (9,098 adjacent), 0 RSD failures in A2 and 0 in B (1,280 pairs); every zero-count flag resolved as a grid artifact |
| 8 | Consequence for existence of skeletons: only through Huang's Theorem 1.4, which is unrefereed and has the Lemma 4.1 gap found in plan P1 (its notes, §5, are not part of the public copy). **Existence is not claimed.** | open (conditional on the Thm 1.4 audit) |

## 1. Setting and notation

$\Omega$ is a convex polygon, $g$ its exterior Green function with pole at $\infty$, $\mu$ its equilibrium measure (a probability measure on $\partial\Omega$ with full support), so that for all $w\in\mathbb C$

```math
g(w)=\int\log|w-x|\,d\mu(x)-\log\operatorname{cap}\Omega ,
```

$g=0$ on $\overline\Omega$, $g$ is continuous on $\mathbb C$ and real analytic off $\partial\Omega$. For an edge $L_i$ with line $\ell_i$ and reflection $\sigma_i$, $g_i=-g\circ\sigma_i$. For a pair $i\ne j$, $W=W_{i,j}$ is the closed wedge (strip if $\ell_i\parallel\ell_j$) bounded by $\ell_i,\ell_j$ that contains $\Omega$, $\delta=\delta_{i,j}\in[0,\pi)$ its opening, $p$ its apex, $S_{i,j}=\{z\in W:\ g_i(z)=g_j(z)\}$. For $z\in W$, $\sigma_iz\in\sigma_iW$ and $\sigma_iW\cap\operatorname{int}W=\emptyset$, so $\sigma_iz\notin\operatorname{int}\Omega$; $\nabla g_i(z)$ exists iff $\sigma_iz\notin\partial\Omega$ iff $z\notin L_i$ (because $\sigma_iW\cap\overline\Omega\subset\ell_i\cap\overline\Omega=L_i$).

Polar coordinates about $p$: $W=\{p+re^{i\theta}:\ 0\le\theta\le\delta\}$ after a rigid motion, with $\ell_i$ the line $\theta\in\{0,\pi\}$ and $\ell_j$ the line $\theta\in\{\delta,\delta+\pi\}$. Then $\sigma_i(p+re^{i\varphi})=p+re^{-i\varphi}$, $\sigma_j(p+re^{i\varphi})=p+re^{i(2\delta-\varphi)}$, and $\rho=\sigma_j\sigma_i$ is the rotation by $2\delta$ about $p$. Write $R(\theta)=R_r(\theta)=\partial_\theta\, g(p+re^{i\theta})$ (rotational derivative).

**Definition 1.3 restated.** Strict descent for $(i,j)$ fails iff some $z\in S_{i,j}$ (with both gradients defined) has $\nabla g_i(z)=\lambda\nabla g_j(z)$ with $\lambda>0$. (Gradients never vanish: $|\nabla g|>0$ off $\overline\Omega$, e.g. by the cone argument of E2.)

## 2. The rotational criterion (RSD), proof

**Lemma R (proposed).** Let $z=p+re^{i\varphi}\in S_{i,j}$, $r>0$, both gradients defined, $u=\sigma_iz$, $w=\sigma_jz=\rho u$. Then $\partial_\varphi g_i(p+re^{i\varphi})=R(-\varphi)$ and $\partial_\varphi g_j(p+re^{i\varphi})=R(2\delta-\varphi)$. Hence if $R(2\delta-\varphi)>0>R(2\pi-\varphi)$, then $\nabla g_i(z)$ and $\nabla g_j(z)$ are not positively parallel.

*Proof.* $g_i(p+re^{i\varphi})=-g(p+re^{-i\varphi})$; differentiate in $\varphi$: $+R(-\varphi)$. Likewise $g_j(p+re^{i\varphi})=-g(p+re^{i(2\delta-\varphi)})$ gives $+R(2\delta-\varphi)$. The angular derivative at $z$ is $\langle\nabla g_\bullet(z),\,i(z-p)\rangle$; if $\nabla g_i=\lambda\nabla g_j$ with $\lambda>0$ the two angular derivatives have the same sign. $\square$

## 3. Lemma U and Theorem A

**Lemma U (proposed).** Let $\nu$ be a finite positive Borel measure, not the zero measure, with compact support in the closed wedge $W=\{p+\rho e^{i\alpha}:\rho\ge0,\ 0\le\alpha\le\delta\}$, $0<\delta<\pi$, and assume $\nu(\{p\}\cup\text{one boundary ray})<\nu(\mathbb C)$, i.e. $\nu$ is not carried by a single ray from $p$ union $\{p\}$. Let $U(w)=\int\log|w-x|\,d\nu(x)$. Fix $r>0$ and let $R(\theta)=\partial_\theta U(p+re^{i\theta})$ for $\theta\in(\delta,2\pi)$. Then $R>0$ on $(\delta,\pi]$, $R<0$ on $[\pi+\delta,2\pi)$, and $R$ has exactly one zero $\theta^*$ in $(\pi,\pi+\delta)$, where $R'(\theta^*)<0$. Consequently, wherever $U$ is continuous on the closed arc $\{p+re^{i\theta}:\delta\le\theta\le2\pi\}$, it is strictly increasing on $[\delta,\theta^*]$ and strictly decreasing on $[\theta^*,2\pi]$.

*Proof.* (1) *Kernel.* Write $w-p=e^{s+i\theta}$, $x-p=e^{s_x+i\theta_x}$ ($x\ne p$; atoms at $p$ contribute the constant $\log r$ and drop out of $R$). Then $\log|w-x|=\mathrm{Re}\log(e^{\xi}-e^{\xi_x})$ with $\xi=s+i\theta$, and $\partial_\theta\mathrm{Re}F=-\mathrm{Im}F'(\xi)$, $F'(\xi)=\tfrac12\bigl(1+\coth\tfrac{\xi-\xi_x}{2}\bigr)$, $\mathrm{Im}\coth\frac{\sigma+i\tau}{2}=-\frac{\sin\tau}{\cosh\sigma-\cos\tau}$. So, differentiating under the integral (the arc $\theta\in(\delta,2\pi)$ lies outside $W\supset\operatorname{supp}\nu$, at positive distance on compact sub-arcs),

```math
R(\theta)=\frac12\int k\bigl(s-s_x,\ \theta-\theta_x\bigr)\,d\nu(x),\qquad k(\sigma,\tau)=\frac{\sin\tau}{\cosh\sigma-\cos\tau}.
```

(2) *Signs on the side arcs.* For $x\in W$, $\theta_x\in[0,\delta]$, so $\tau=\theta-\theta_x\in[\theta-\delta,\theta]$. If $\theta\in(\delta,\pi]$ then $\tau\in(0,\pi]$, $\sin\tau\ge0$, with equality only for $\tau=\pi$, i.e. $\theta=\pi$ and $\theta_x=0$; by the non-degeneracy assumption $R(\theta)>0$. Symmetrically $R<0$ on $[\pi+\delta,2\pi)$.

(3) *Down-crossings in the middle.* Fix $\theta\in(\pi,\pi+\delta)$; the relevant $\tau$ form the interval $I_\theta=[\theta-\delta,\theta]\subset(0,2\pi)$. A direct computation (checked exactly, `lemma_u_check_out.txt` item 3) gives, with $D=\cosh\sigma-\cos\tau>0$,

```math
D^2\,(\partial_\tau k+\lambda k)=\cosh\sigma\,(\cos\tau+\lambda\sin\tau)-1-\lambda\sin\tau\cos\tau .
```

*Claim:* there is $\lambda=\lambda(\theta)$ with (i) $\cos\tau+\lambda\sin\tau\le0$ and (ii) $\lambda\sin\tau<1$ for all $\tau\in I_\theta$. Given the claim, since $\cosh\sigma\ge1$,

```math
D^2(\partial_\tau k+\lambda k)\le(\cos\tau+\lambda\sin\tau)-1-\lambda\sin\tau\cos\tau=(1-\cos\tau)(\lambda\sin\tau-1)<0
```

for all $\sigma\in\mathbb R$, $\tau\in I_\theta$ (the identity is exact, item 3; $1-\cos\tau>0$ on $(0,2\pi)$). Hence $R'(\theta)+\lambda R(\theta)=\frac12\int(\partial_\tau k+\lambda k)\,d\nu<0$, and at any zero of $R$ in $(\pi,\pi+\delta)$ we get $R'<0$.

*Proof of the claim.* Put $\lambda=\tan\tau_0$, $\tau_0\in(-\pi/2,\pi/2)$; then $\cos\tau+\lambda\sin\tau=\sec\tau_0\cos(\tau-\tau_0)$, so (i) holds iff $I_\theta\subset[\tau_0+\pi/2,\tau_0+3\pi/2]$ iff $\tau_0\in J=[\theta-3\pi/2,\ \theta-\delta-\pi/2]$, an interval of length $\pi-\delta>0$ inside $(-\pi/2,\pi/2)$. Three cases.
- $\delta+\pi/2\le\theta\le3\pi/2$: $0\in J$; take $\lambda=0$; (ii) is trivial.
- $\theta>3\pi/2$: take $\tau_0=\theta-3\pi/2$, so $\lambda=-\cot\theta=\cot\gamma>0$ with $\gamma=2\pi-\theta\in(\pi-\delta,\pi/2)$. (ii) matters only where $\sin\tau>0$, i.e. $\tau\in[\theta-\delta,\pi)$; there $\tau\ge\theta-\delta>\pi/2$, so $\sin\tau\le\sin(\theta-\delta)=\sin\varepsilon$ with $\varepsilon=\gamma+\delta-\pi\in(0,\gamma)$. Then $\lambda\sin\tau\le\cot\gamma\,\sin\varepsilon<\cot\gamma\sin\gamma=\cos\gamma<1$.
- $\theta<\delta+\pi/2$: mirror image. Take $\tau_0=\theta-\delta-\pi/2$, $\lambda=-\cot\gamma'$ with $\gamma'=\theta-\delta\in(\pi-\delta,\pi/2)$. (ii) matters only where $\sin\tau<0$, i.e. $\tau\in(\pi,\theta]$, where $|\sin\tau|\le\sin(\theta-\pi)=\sin\varepsilon'$, $\varepsilon'=\gamma'+\delta-\pi\in(0,\gamma')$ (note $\theta<3\pi/2$). Then $\lambda\sin\tau\le\cot\gamma'\sin\varepsilon'<\cos\gamma'<1$.

(4) *Conclusion.* $R$ is real analytic on $(\delta,2\pi)$, positive at $\pi$, negative at $\pi+\delta$, so it has a zero in $(\pi,\pi+\delta)$; every zero there is a strict down-crossing, so two zeros would need an up-crossing between them: exactly one zero $\theta^*$. Monotonicity follows; at the endpoints use continuity of $U$. $\square$

**Theorem A (proposed).** Let $\Omega$ be a convex polygon and $i\ne j$ with $\ell_i\not\parallel\ell_j$. Then no $z\in S_{i,j}$ at which both gradients exist has $\nabla g_i(z)$ positively parallel to $\nabla g_j(z)$. In fact RSD holds: $R(\theta_w)>0>R(\theta_u)$ for $u=\sigma_iz$, $w=\sigma_jz$.

*Proof.* Apply Lemma U to $\nu=\mu$ ($\operatorname{supp}\mu=\partial\Omega\subset W$, not on one ray; $g$ is continuous). Case $z\ne p$: $z=p+re^{i\varphi}$, $\varphi\in[0,\delta]$; $\theta_w=2\delta-\varphi\in[\delta,2\delta]$ and $\theta_u=2\pi-\varphi\in[2\pi-\delta,2\pi]$ lie on the arc $[\delta,2\pi]$, with $\theta_w<\theta_u$ and $g(w)=g(u)$. By strict unimodality $\theta_w<\theta^*<\theta_u$. If $\theta_w\in(\delta,2\pi)$ then $R(\theta_w)>0$ (it lies on the increasing side and is not $\theta^*$; $R(\theta_w)=0$ would make it a critical point). If $\theta_w=\delta$, then $w=z\in\ell_j\setminus L_j$ (gradient defined), $w\notin\overline\Omega$, and $R(\delta)=\frac12\int k\,d\mu>0$ by the sign argument (2) with $\tau\in[0,\delta]$, equality only on the ray $\theta_x=\delta$. Symmetrically $R(\theta_u)<0$. Lemma R concludes. Case $z=p$ (only for a non-adjacent pair; for an adjacent pair $p\in L_i$): $\nabla g_j(p)=\rho^*\nabla g_i(p)$ with $\rho^*$ the rotation by $2\delta\in(0,2\pi)$, never the identity. $\square$

Remarks. (a) Lemma U uses only positivity of $\mu$ and $\operatorname{supp}\mu\subset W$: not convexity of level curves, not the polygon structure, not $n=4$. (b) It is exactly the statement "U_p" of test E7 of the research plan, tested there on 31 pairs; here it is proved. (c) Theorem A covers adjacent and non-adjacent pairs, every $\delta\in(0,\pi)$; for $\delta\le\pi/2$ it re-proves E2.

**Corollary B (proposed).** Every convex polygon satisfies the strict descent condition (Huang, Definition 1.3); that is, Conjecture 1.5 of arXiv:2604.03861v1 holds. *Proof.* Intersecting pairs: Theorem A. Parallel pairs ($\delta=0$): E2 below. Any parallel point on $S_{i,j}$ is then antiparallel, so $\nabla g_i\cdot\nabla g_j<0$. $\square$

**What Corollary B does not give.** Existence of a skeleton follows only through Huang's Theorem 1.4 (unrefereed v1), whose Lemma 4.1 has a gap for $\delta>\pi/2$ (plan P1 notes, §5; not part of the public copy). Theorem A also shows that on $S_{i,j}\setminus\{p\}$ the gradients are never positively parallel, which is the input Prop. 4.2 needs; whether the rest of §4–5 of Huang goes through at a boundary maximum (apex) is not assessed here.

## 4. E2 and E3: clean statements and proofs (ready for review)

**Lemma C (open cone; proposed).** For $u\in\mathbb C\setminus\overline\Omega$, $\nabla g(u)=\int\frac{u-x}{|u-x|^2}\,d\mu(x)$. For $z\in W_{i,j}\setminus L_i$, $\nabla g_i(z)=\int\frac{\sigma_ix-z}{|\sigma_ix-z|^2}\,d\mu(x)$, and $\nabla g_i(z)$ lies in the **interior** of the closed convex cone $K_i(z)=\{t(y-z):\ t\ge0,\ y\in\sigma_i\overline\Omega\}$, which has opening $<\pi$.

*Proof.* Differentiate the potential under the integral. $g_i(z)=-\int\log|\sigma_iz-x|\,d\mu+c=-\int\log|z-\sigma_ix|\,d\mu+c$ because $\sigma_i$ is an isometry and an involution, which gives the formula. $z\notin\sigma_i\overline\Omega$ (§1), and $\sigma_i\overline\Omega$ is compact and convex, so $K_i(z)$ is a closed convex cone of opening $<\pi$ and the cone over the convex set equals the set of positive combinations. The integrand lies in $K_i(z)$, so does the integral. If it lay on the boundary of $K_i(z)$, take a linear functional $\ell\ge0$ on $K_i(z)$ vanishing at it; then $\int\ell(\sigma_ix-z)|\sigma_ix-z|^{-2}d\mu=0$ with a non-negative integrand forces $\mu$ to be carried by the line $\{\ell(\sigma_i\cdot-z)=0\}$, impossible since $\operatorname{supp}\mu=\partial\Omega$ is not contained in a line. It is nonzero for the same reason. $\square$

**E2, cone lemma (proposed).** If $\delta_{i,j}\le\pi/2$ (including $\delta=0$, parallel lines), then at every $z\in S_{i,j}$ where both gradients exist, $\nabla g_i(z)$ and $\nabla g_j(z)$ are not positively parallel. So the pair satisfies Definition 1.3.

*Proof.* Wedge case $0<\delta\le\pi/2$, coordinates of §1, $z=p+re^{i\varphi}$, $\varphi\in[0,\delta]$ (if $z=p$ take $\varphi=0$). Let $\Lambda$ be the line through $p$ with direction $e^{i\varphi}$, $H^-$ the closed half-plane of directions $[\varphi-\pi,\varphi]$ and $H^+$ that of $[\varphi,\varphi+\pi]$. Then $\sigma_iW$ (directions $[-\delta,0]$) lies in $H^-$, because $-\delta\ge\varphi-\pi$ (as $\varphi\le\delta\le\pi-\delta$) and $0\le\varphi$; and $\sigma_jW$ (directions $[\delta,2\delta]$) lies in $H^+$, because $\delta\ge\varphi$ and $2\delta\le\pi\le\varphi+\pi$. Since $z\in\Lambda=\partial H^\pm$, every vector $y-z$ with $y\in\sigma_i\overline\Omega\subset H^-$ points into the closed half-plane of vectors $V^-=\{v:\ \mathrm{Im}(v e^{-i\varphi})\le0\}$, so $K_i(z)\subset V^-$; likewise $K_j(z)\subset V^+=\{v:\ \mathrm{Im}(ve^{-i\varphi})\ge0\}$. Hence $\operatorname{int}K_i(z)\subset\operatorname{int}V^-$ and $\operatorname{int}K_j(z)\subset\operatorname{int}V^+$, which are disjoint. By Lemma C the gradients lie in these interiors, so they are not positively parallel. Strip case $\delta=0$: the line through $z$ parallel to $\ell_i$ separates $\sigma_iW$ and $\sigma_jW$ in the same way. $\square$

Consequences (proposed, via E2 alone, no Lemma U needed): rectangles and non-obtuse triangles satisfy Definition 1.3; in a quadrilateral, only adjacent pairs at obtuse vertices and opposite pairs with $\alpha_k+\alpha_{k+1}>3/2$ (angles in units of $\pi$) have $\delta>\pi/2$.

**E3, chord lemma (proposed).** Let $z\in W_{i,j}\setminus(L_i\cup L_j)$ lie in an open segment $(y_i,y_j)$ with $y_i\in\sigma_i\overline\Omega$, $y_j\in\sigma_j\overline\Omega$, and $e=(y_j-y_i)/|y_j-y_i|$. Then $\langle\nabla g_i(z),e\rangle<0<\langle\nabla g_j(z),e\rangle$; in particular the gradients are not positively parallel. This applies at every vertex $z_k$ to the open triangle $\operatorname{conv}(L_k\cup L_{k+1})$, whatever its angle.

*Proof.* The sublevel sets $K_s=\{g\le s\}$, $s>0$, are convex (level curves of the Green function of a convex set are convex: Pommerenke, *Univalent functions*, Thm 2.9, as cited in the research plan, §3) with real-analytic boundary $\{g=s\}$ and outward normal $\nabla g\ne0$. Put $x_0=\sigma_iy_i\in\overline\Omega$, $b=\sigma_iz\notin\overline\Omega$, $s=g(b)>0$. Then $x_0\in\operatorname{int}K_s$ (as $g(x_0)=0<s$), $b\in\partial K_s$, and for a convex body the outward normal at a boundary point $b$ satisfies $\langle\nabla g(b),b-x_0\rangle>0$ when $x_0$ is interior (a supporting line at $b$ contains no interior point). The direction $b-x_0$ is a positive multiple of $\sigma_i^*e$, so $\langle\nabla g(b),\sigma_i^*e\rangle>0$ and $\langle\nabla g_i(z),e\rangle=-\langle\sigma_i^*\nabla g(b),e\rangle=-\langle\nabla g(b),\sigma_i^*e\rangle<0$. The same argument with $y_j$ and $-e$ gives $\langle\nabla g_j(z),e\rangle>0$. For the vertex triangle: $L_k\subset\sigma_k\overline\Omega$ and $L_{k+1}\subset\sigma_{k+1}\overline\Omega$ (fixed by the reflections), and every point of the open triangle lies on an open segment joining a point of $L_k$ to a point of $L_{k+1}$. $\square$

**Lean note.** The plane geometry in E2 (two reflected wedges in opposite closed half-planes through $z$ when $\delta\le\pi/2$), the cone fact of Lemma C for finite sums, and the one-variable kernel inequality of Lemma U step (3) (trigonometric and hyperbolic functions only) are formalizable in Lean 4 with Mathlib at moderate cost. The potential-theoretic wrapper (equilibrium measure, Green function, differentiation under the integral for that measure) is not available in Mathlib: infeasible here, as the research plan (§7) says.

## 5. Model case and the second route (the $\psi=\arg H$ picture)

The model case asked for (obtuse vertex $p$ of a triangle, interior angle $\delta\in(\pi/2,\pi)$, and of a parallelogram) is the adjacent case of Theorem A with $\Omega$ a triangle or a parallelogram. Each step has status **proposed**; no step is missing. Before Lemma U was found, the attempt went as follows. It is kept because it gives an independent geometric reading, and because it was the numerical instrument of implementation A2.

- (S1, proposed) $H(v)=(v-p)\Phi'(v)$, $\Phi=\log\zeta(v)$, is analytic on $D=\mathbb C\setminus\overline\Omega$, and $R_pg=-\mathrm{Im}\,H$. For $p\in\partial\Omega$, $\mathrm{Re}\,H=r\,\partial_rg>0$ on $D$ (ray monotonicity from a point of $\overline\Omega$, strict because a line through an interior point of the convex set $\{g\le s\}$ is not a supporting line). So $\psi=\arg H\in(-\pi/2,\pi/2)$ is a bounded harmonic function with explicit boundary values: $\psi=\arg(v-p)-\arg\nu_k$ on edge $k$ (outer normal $\nu_k$), $\psi=\pm\pi/2$ on the two edges through $p$, $\psi(\infty)=0$. In the $\zeta$-plane, $H=(f(\zeta)-p)/(\zeta f'(\zeta))$.
- (S2, proposed) $N_p=\{\psi=0\}\setminus W$ is one analytic arc from $p$ to $\infty$ inside $-W$, with no critical point of $\psi$, asymptotic to the direction $p-c$ ($c$ the conformal centre). Proof: $\psi\ne0$ on the side sectors; near $p$ one branch along the exterior bisector; near $\infty$, $\psi=\mathrm{Im}((c-p)/v)+O(v^{-2})$ with $c\ne p$, so exactly one end in $-W$; no closed nodal loops (maximum principle). This is test E7(b) of the research plan, now proved.
- (S3, proposed; identity checked exactly, `identities_k_out.txt` item 3) $\chi:=\partial_\theta\psi=\mathrm{Re}(1-H\Lambda)$ with $\Lambda=1+\zeta f''/f'=1+\sum_k\beta_k\zeta_k/(\zeta-\zeta_k)$ (item 2), and on $N_p$, $\chi=1-|v-p|\,\kappa(v)$, $\kappa$ the curvature of the level curve through $v$ (items 1, 5: $\kappa|\zeta f'|=\mathrm{Re}\,\Lambda=\sum_k\beta_k(|\zeta|^2-1)/(2|\zeta-\zeta_k|^2)$). Near $p$, $\chi\to\nu=1/(2-\alpha)$ (item 4: $r\kappa\to1-\nu$); near $\infty$, $\chi\sim|p-c|/r$.
- (S4, proposed) $U_p$ (unimodality on circles), $U'_p$ (on level curves), and the curvature criterion $\chi>0$ on $N_p$ ("$p$ lies inside the osculating circle at every foot of a normal from $p$ in $-W$") are equivalent, and each implies RSD.
- At this point the attempt identified the missing harmonic-function lemma as $\chi>0$ on $N_p$. **Lemma U supplies it**: by Lemma U, $R$ has a single down-crossing on each circle, which is $U_p$, hence the curvature criterion. Geometric corollary (proposed): for any $t>0$ and any point $v$ of the level curve $\{g=t\}$ outside $W$ whose normal passes through the vertex $p$, $|v-p|<1/\kappa(v)$.

## 6. Decisive test: RSD with the nodal-arc distance as margin (numerical)

**Implementations.**
- **A2** (`rsd_survey.py`, $\zeta$-plane, level curves). The lift of $S_{i,j}$ is traced by `sc_ext.trace`. Every used point is re-solved by Newton on its level circle; the lift residual after this is $\le$ 2e-15 relative. On each selected level $|\zeta|=e^t$, $f$ is computed on the whole circle by FFT of $f'$ ($N\ge32/t$; it agrees with the quadrature $f$ of `sc_ext` to 8e-16). It counts the zeros of $\mathrm{Im}\,H$ outside $W$ and evaluates $\chi$ there, checks the RSD sign product $\mathrm{Im}H(u)\,\mathrm{Im}H(\rho u)<0$, and records the **margin**: the polar-angle gap about $p$ between $u$ (resp. $\rho u$) and the nearest zero of $\mathrm{Im}\,H$ on the same level curve.
- **B** (`rsd_survey.py b_pair`, $z$-plane, circles about $p$): P1's SCB engine (prevertices solved from the vertices, Newton inverse). No lift, ODE or FFT. On 28 circles about $p$ it finds $S_{i,j}$ as the roots of $g(p+re^{i(2\delta-\varphi)})-g(p+re^{-i\varphi})$, checks the sign product of $\partial_\theta g$, counts the zeros of $\partial_\theta g$ on the arc outside $W$ (the $U_p$ test), and records the margin as the angular gap on the same circle.
- Run on every 8th/16th/32nd shape cycle, plus every pair A2 flags (RSD fail, gap < 0.02, or more than one zero).

**Shapes.** P1's nine vertex strata (generic, flat, needle, shortedge, parallelo, trapezoid, thin, digon, lens2; $(\beta,\theta)$ from SCB's prevertex solve, moment condition projected to 1e-16), plus `tri` (random triangles with an obtuse angle up to $0.999\pi$), `para` (parallelograms with $\beta$ down to 0.003), and `abq` (extreme $(\beta,\theta)$ quadrilaterals: $\beta$ down to 0.002, prevertex gaps down to 0.005). All pairs with $\delta>\pi/2$ are tested.

**Results** (`summary.txt`; numerical). There are **10,408 pairs with δ > π/2** from 4,822 shapes; 9,098 are adjacent (obtuse vertices) and 1,310 non-adjacent. There were 0 shape errors and 0 A2 errors. B ran on 1,280 of these pairs. Gap = the margin (radians, polar angle about p, on the same level curve for A2 and on the same circle for B). The column χ(1+e^t) is the scale-free curvature margin of §5 (S3), minimised over N_p, adjacent pairs only.

| stratum | shapes | pairs (adj) | RSD fail A2 | RSD fail B | zero count ≠ 1 (A2 level curves) | U_p count ≠ 1 (B circles) | min gap A2 | min gap B | min χ(1+e^t) | status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| generic | 346 | 828 (703) | 0 | 0 | 0 | 0 | 0.0423 | 0.1856 | 0.209 | numerical, pass |
| flat | 458 | 995 (791) | 0 | 0 | 0 | 0 | 0.0043 | 0.0039 | 0.109 | numerical, pass |
| needle | 346 | 879 (761) | 0 | 0 | 0 | 0 | 0.0021 | 0.0019 | 0.307 | numerical, pass |
| shortedge | 457 | 1071 (910) | 0 | 0 | 0 | 0 | 0.0877 | 0.1528 | 0.295 | numerical, pass |
| parallelo | 347 | 695 (695) | 0 | 0 | 0 | 0 | 0.0297 | 0.2263 | 0.069 | numerical, pass |
| trapezoid | 457 | 929 (914) | 0 | 0 | 0 | 0 | 0.0588 | 0.1927 | 0.197 | numerical, pass |
| thin | 347 | 874 (693) | 0 | 0 | 0 | 9 (artifact, below) | 0.0013 | 0.0003 | 0.016 | numerical, pass |
| digon | 457 | 914 (914) | 0 | 0 | 0 | 27 (artifact, below) | 0.0021 | 0.0001 | 0.012 | numerical, pass |
| lens2 (δ → π, opposite pairs) | 347 | 1030 (692) | 0 | 0 | 0 | 0 | 0.0003 | 0.0000 | 0.010 | numerical, pass |
| tri (obtuse triangles) | 457 | 457 (457) | 0 | 0 | 0 | 0 | 0.0122 | 0.0110 | 0.031 | numerical, pass |
| para (parallelograms) | 346 | 692 (692) | 0 | 0 | 1 (artifact, below) | 0 | 0.0096 | 0.0075 | 0.042 | numerical, pass |
| abq (extreme β, θ) | 457 | 1044 (876) | 0 | 0 | 0 | 0 | 0.0067 | 0.0066 | 0.133 | numerical, pass |
| **total** | **4822** | **10408 (9098)** | **0** | **0** | 1 artifact | 36 artifacts | 0.0003 | 0.0000 | 0.010 | **numerical, pass** |

Checks and flags.
- **A2 lift residual** after polishing: ≤ 3.4e-15 relative on every used point. The **χ > 0** test (adjacent pairs): 0 non-positive values.
- **B U_p flags.** 36 circles were flagged as "0 zeros", all at near-flat vertices (thin, digon). They are grid artifacts of B's 360-point arc. Re-run at 3,600 points: `diag_bup_out.txt` (2 pairs, both count 1) and `diag_bup_all_out.txt` (all 36 pairs, see §6 note below). In none of them did RSD fail.
- **A2 zero-count flag.** One level was flagged (shape 1606, para, pair (2,3), t = 0.038): there the arc of the level curve outside W is under 3 grid cells wide. Refined with 20,001 sub-samples (`diag_a2zero_out.txt`), it has exactly 1 zero, with χ = 0.25.
- **Small margins.** The smallest gaps all sit at near-flat vertices (δ up to 0.9999π). There the gap tends to πβ, as §5 (S2) predicts (for example 0.00302 = π·0.00096 for shape 78 of run 1). They are small but have a definite sign. Lemma U explains why no smaller value can cross zero.
- **Run 1** (`run1_nopolish/`, 259 pairs) flagged 2 RSD "failures" at t < 5e-3 next to flat vertices. Both came from ODE drift of the trace (lift residual 1e-7, Newton polish shift 3e-4); after polishing both pass, with gap → πβ. A2 has polished every point since then.
- **A2 vs B gap.** The two use different definitions (level curve vs circle). Median relative difference 4%. Where the gap is small B is lower, because its circle sampling is coarse.

**§6 note, B re-check** (`python diag_bup.py <36 pairs> > diag_bup_all_out.txt`; numerical). All 36 flagged pairs were re-run at M = 3,600 arc points. Every one gives `up_min = up_max = 1` (exactly one zero of ∂_θ g on every circle, i.e. U_p) and `rsd_fail = 0`. The flags were resolution artifacts.

## 7. Commands run

```
python rsd_survey.py selftest                                   # A2 vs B on 6 shapes; FFT f vs quadrature f
python identities_k.py > identities_k_out.txt                   # exact identities (sympy): ALL IDENTITIES OK
python lemma_u_check.py > lemma_u_check_out.txt                 # kernel inequality, Lemma U on random measures
python rsd_survey.py run survey_s{0,1}.jsonl {0,1} 2 4800 8     # run 1: no polish; stopped (run1_nopolish/)
python rsd_survey.py run survey_s{0,1}.jsonl {0,1} 2 4800 16    # run 2 part 1 (polished, 9+7 levels; run2_part1/)
python rsd_survey.py run survey_p2_s{0,1}.jsonl {0,1} 2 6000 32 256 light   # run 2 part 2 (6+4 levels)
python summarize.py run2_part1/survey_s*.jsonl survey_p2_s*.jsonl > summary.txt
python diag_bup.py 247:0,1 162:3,0 > diag_bup_out.txt          # first two B U_p flags, M = 360 and 3600
python diag_bup.py <36 flagged pairs> > diag_bup_all_out.txt    # all B U_p flags, M = 3600
python diag_a2zero.py > diag_a2zero_out.txt                     # the one A2 zero-count flag
```

Versions (`versions.txt`): Python 3.12.10, numpy 2.5.5, scipy 1.18.1, mpmath 1.3.0, sympy 1.14.0, python-flint 0.7.1 (not used). `OMP_NUM_THREADS=1`; at most two heavy processes.

## 8. Outcome of the decisive test

RSD did not fail for any pair in both implementations; no rotation centre or translation field change was needed. **ALIVE.** The model case closed analytically; the second stopping clause (two runs without a proof of disjointness for triangles) does not apply.

## 9. Next step

1. A priority check aimed at **Lemma U** itself (angular unimodality and monotonicity of logarithmic potentials of measures in a wedge or half-plane; circular symmetrization; "angular derivative" kernels $\sin\tau/(\cosh\sigma-\cos\tau)$). It may be classical, and Corollary B may be known in the skeleton literature since 2026-04.
2. A written proof of Corollary B, `PROOF.md`, from §2–4 (Lemma C, E2, Lemma R, Lemma U, Theorem A, Corollary B), then review by independent referees. Points for the referees: the differentiation under the integral; the endpoint cases $\theta_w=\delta$, $\theta_u=2\pi$; the non-degeneracy of $\mu$; Definition 1.3's domain ($S_{i,j}$ unbounded; gradients undefined only on $L_i\cup L_j$).
3. Computations: Lemma U is analytic; the only computations are the exact identities (`identities_k.py`, `lemma_u_check.py` item 3). They need an independent second check (another CAS, or by hand in `PROOF.md`).
4. Lean: the kernel inequality (step 3 of Lemma U, case analysis included) and the E2 geometry are feasible targets.
5. Existence (T2) still needs an audit of Huang's Theorem 1.4 (the gap of plan P1, §5). Theorem A gives "never positively parallel on $S_{i,j}\setminus\{p\}$" for every pair, which is the hypothesis Prop. 4.2 uses.

## 10. Files

Files of this table that are not in this repository are omitted from the public copy.

| File | Content |
| --- | --- |
| `rsd_survey.py` | A2 and B implementations, shape strata, driver, self-test |
| `summarize.py`, `summary.txt` | survey summary (tables above) |
| `identities_k.py`, `identities_k_out.txt` | exact sympy checks: Poisson kernel identity, $\zeta f''/f'$, the $\chi$ identity, corner limit $1-\nu$, level-curve curvature |
| `lemma_u_check.py`, `lemma_u_check_out.txt` | kernel inequality on a grid; Lemma U on random atomic measures; exact algebra of the proof |
| `run1_nopolish/` | first survey run without Newton polishing; its two RSD flags were trace drift, see §6 |
| `run2_part1/`, `survey_p2_s*.jsonl` | the survey records (one JSON line per shape) |
| `versions.txt` | tool versions |
| `diag_bup.py`, `diag_bup_out.txt`, `diag_bup_all_out.txt` | re-check of B's U_p flags at 3,600 arc points |
| `diag_a2zero.py`, `diag_a2zero_out.txt` | refinement of A2's single zero-count flag |
| `count_pairs.py` | pair counter used to stop the survey at 10^4 |
