# Huang's Conjecture 1.5 on strict descent for convex polygons

Sukhraj Sachdeva, 2026-11-29

Disclosure: Human researcher assisted by AI systems during search, proof drafting, and verification. Internally audited and computationally verified, externally unrefereed.

**Expert verification required.** Verified so far with:

- **Internal review by AI referees** (Anthropic Claude models, each blind to the others): a checker (Opus), an adversarial referee (Fable) and, from round 2, an arbiter (Sonnet). Nine rounds on 2026-11-28 and 2026-11-29, each on a fixed commit of the supplementary proof document; the last reviewed commit is `b7625ee`. Rounds 1 to 4 reported minor issues only; rounds 5 to 9 also reported major issues, in the treatment of the readings (and, in round 6, one circular step); the round records note no error in the in-scope mathematics in rounds 7, 8 and 9. In round 8 the arbiter accepted with no issue. Round 9 had one major item (a summary clause stated without the qualifiers of the main statement) and 13 minor items; all were fixed, the fixes were checked item by item against the referees' items, and the proof was accepted on that basis, without a tenth round. No commit received two reviews with zero issues, and the two commits after `b7625ee` (the round-9 fixes and a status-word sync) were checked item by item by the AI system that coordinated the review (not a referee).
- **A mechanical quotation check**: every quotation of the source in the supplementary proof document matches a committed copy of the source (259 spans: 145 match, 114 explained as non-quotations, 0 unexplained).
- **Numerical cross-checks** (floating point, one implementation each, plus one exact polynomial computation). They are evidence only, not certificates, and no step of the proof uses them.
- **No formalization.** Nothing is formalized in Lean or in any other proof assistant.

## Summary

Let $\Omega$ be a convex polygon with edges $L_1,\dots,L_n$, and let $g$ be the Green function of the complement of $\Omega$ with pole at infinity. For each edge, let $g_k = -g\circ\sigma_k$, where $\sigma_k$ is the reflection in the line $\ell_k$ through $L_k$. For two edges, let $W_{i,j}$ be the closed wedge (or strip) cut out by $\ell_i$ and $\ell_j$ that contains $\Omega$, and let $S_{i,j}$ be the set of points of $W_{i,j}$ where $g_i = g_j$. L. Huang ([arXiv:2604.03861](https://arxiv.org/abs/2604.03861), v1, 2026-04-04) says that $\Omega$ satisfies the strict descent condition (his Definition 1.3) if, at every point of every $S_{i,j}$ where the two gradients are parallel, their inner product is negative. His Theorem 1.4 states that this condition implies the existence of an electrostatic skeleton, and his Conjecture 1.5 states that every convex polygon satisfies it. We prove that, for every convex polygon, the two gradients are never positive multiples of each other at any point of $S_{i,j}$ where both exist. This proves Huang's Conjecture 1.5 under the standard reading of the printed statement. Combined with Huang's Theorem 1.4, this conditionally resolves the existence problem posed by E. B. Saff in 2003 for convex polygons: every convex polygon has an electrostatic skeleton (with the support properties stated in that theorem). The result is conditional on the proof of Theorem 1.4 in Huang's preprint, which we use as stated and have not independently checked; this takes Definition 1.3, the hypothesis of Theorem 1.4, in the standard reading. Under some literal readings the printed statement fails; those, and the readings we leave open, are listed below.

## The theorem

**Main Theorem.** Let $\Omega$ be a convex polygon. For all $i \ne j$ and every $z \in S_{i,j}$ at which $\nabla g_i(z)$ and $\nabla g_j(z)$ exist, $\nabla g_i(z)$ is not a positive multiple of $\nabla g_j(z)$. Consequently, if the two gradients are parallel, then

```math
\langle \nabla g_i(z), \nabla g_j(z) \rangle < 0 .
```

That is, $\Omega$ satisfies the strict descent condition, and Conjecture 1.5 holds, under the **standard reading**:

- Huang's $\Omega$ is the open polygon, so that his sentence defining $W_{i,j}$ gives the wedge above;
- the vertices are the corners, and "two distinct Schwarz reflections" means two distinct indices (which, with corners as vertices, tests the same pairs as two distinct functions);
- a point of $S_{i,j}$ where a gradient does not exist is not tested;
- the gradient is the usual two-sided gradient, "parallel" means real multiples of each other, and the dot is the Euclidean inner product;
- Huang's $g$ is the Green function with pole at infinity, or a positive multiple of it, or it plus a constant (these give the same condition).

The section "Other readings of the printed statement" of the paper lists further readings under which the theorem holds.

**The key lemma.** Let $0<\delta<\pi$ and let $W$ be the closed wedge of opening $\delta$ with apex $0$, bounded by the rays at angles $0$ and $\delta$. Let $\nu$ be a finite positive Borel measure with compact support in $W$ that is carried by neither closed boundary ray. Then, for every $r>0$, the function

```math
G(\theta) = \int \log\lvert r e^{i\theta} - x\rvert \; \mathrm{d}\nu(x)
```

is strictly increasing and then strictly decreasing on the arc $\delta < \theta < 2\pi$ outside the wedge, with its maximum at a single point of $(\pi, \pi+\delta)$. The two reflections send a point of the wedge to two points of this arc at which $G$ (for $\nu$ the harmonic measure of the polygon) takes equal values; unimodality puts them on opposite sides of the maximum, so the rotational derivatives of $g_i$ and $g_j$ have opposite signs. The proof of the lemma uses the explicit kernel

```math
k(\sigma,\tau) = \frac{\sin\tau}{\cosh\sigma - \cos\tau},
```

which is $2\pi$ times the Poisson kernel of the upper half-plane, and a common multiplier that makes every zero of $G'$ in the middle of the arc a strict down-crossing.

**At the common vertex of two adjacent edges** neither gradient exists (the exterior conformal map has a corner singularity there), so that point is never tested under the standard reading.

## Literal readings under which the printed statement fails

- **Flat vertices with distinct indices.** If points of angle $\pi$ may be listed as vertices and "distinct" means distinct indices, a vertex list satisfies Definition 1.3 exactly when it lists no point of angle $\pi$. Two listed edges on one line give $g_i = g_j$ on a whole half-plane, with equal non-zero gradients. So Conjecture 1.5 is false if every vertex list is required to satisfy the condition, and it holds if some vertex list is.
- **Gradients required to exist.** If both gradients must exist at every point of every $S_{i,j}$ (for any of six natural meanings of the gradient on the boundary of the wedge), no convex polygon satisfies Definition 1.3, so Conjecture 1.5 is false; if the definition is taken to apply only to polygons where the gradients exist, it applies to none, and the conjecture has no literal truth value.
- **Closed polygon, sentence read literally.** If Huang's $\Omega$ is the closed polygon or its boundary curve, no component of the complement of the two lines contains $\Omega$, so $W_{i,j}$ has no referent; the conjecture is then vacuously true, without truth value, or false, according to how such a term is evaluated.

The paper also treats which function Huang's $g$ is (he describes it in six passages), records the outcomes when a reading leaves several candidate functions or determines $g$ as the zero function, and lists the combinations it does not decide as **open**.

## Status of the claims

Status words: *proved* means a complete hand argument that passed the internal review; *numerical* means floating-point or finite evidence, not part of the proof; *open* means not decided here.

| Claim | Status | Evidence |
| --- | --- | --- |
| Huang's Conjecture 1.5 (strict descent, Definition 1.3) for every convex polygon, under the readings stated in the supplementary proof document §1.3–§1.4 (Main Theorem), via the unimodality lemma, the rotational criterion, the separating-line argument for openings at most $\pi/2$ and the corner lemma; combinations in the table "Not decided here" are open | proved | [`proof/PROOF.md`](proof/PROOF.md); quotation check [`proof/scripts/out/2026-11-29-pass/`](proof/scripts/out/2026-11-29-pass/) |
| Numerical cross-checks of the kernel formula, the kernel identities (exact), the multiplier inequality, the unimodality lemma (0 failures on 5,346 circles), the one-atom case and triangles (16 of 18 triangles testable, 0 failures); the earlier unimodality check (4,800 circles, 0 failures) and the survey (10,408 pairs with $\delta > \pi/2$ from 4,822 shapes, 0 failures in each of two implementations); no step of the proof depends on these | numerical | [`proof/prover/kernel_check_out.txt`](proof/prover/kernel_check_out.txt), [`proof/plans/P2/lemma_u_check_out.txt`](proof/plans/P2/lemma_u_check_out.txt), [`proof/plans/P2/summary.txt`](proof/plans/P2/summary.txt) |
| Existence of electrostatic skeletons for all convex polygons | conditional on Huang's Theorem 1.4 (his preprint, not independently checked) | this paper with Huang, Theorem 1.4 |
| Uniqueness of electrostatic skeletons; Huang's Sections 4 and 5 | open | — |

## What is not formalized

Nothing. No Lean formalization was attempted. The final check before release records the feasibility assessment of the supplementary proof document: the kernel inequality, the kernel formula, the unimodality lemma for a general measure, and an abstract form of the two main geometric results were rated feasible; the identification with Huang's Green function was rated infeasible, because Mathlib has no logarithmic potential theory.

## Known results

According to Huang's account, E. B. Saff asked in 2003 whether every convex polygon admits an electrostatic skeleton, and Huang's abstract attributes to Eremenko the conjecture that every convex polygon admits a unique one. Existence is known for simplices ([Eremenko, Lundberg and Ramachandran, arXiv:1309.5483](https://arxiv.org/abs/1309.5483)); Huang credits existence and uniqueness for triangles to [Lundberg and Ramachandran (2015)](https://doi.org/10.5186/aasfm.2015.4020) and existence for regular polygons to [Lundberg and Totik (2013)](https://doi.org/10.1007/s13324-012-0038-1). Huang proves existence for convex kites and isosceles trapezoids ([arXiv:2604.03861](https://arxiv.org/abs/2604.03861)).

## Credit lines

1. **The problem.** Conjecture 1.5 of L. Huang, *Electrostatic skeletons and condition of strict descent*, [arXiv:2604.03861](https://arxiv.org/abs/2604.03861) (v1, 2026-04-04), with his Definition 1.3 (the strict descent condition) and his Theorem 1.4. The question whether every convex polygon has an electrostatic skeleton was raised by E. B. Saff, as reported by [Eremenko, Lundberg and Ramachandran](https://arxiv.org/abs/1309.5483) and, with the year 2003, by Huang. Huang's abstract attributes to Eremenko the conjecture that every convex polygon admits a unique electrostatic skeleton.
2. **Earlier results on the problem.** Existence for simplices (Eremenko, Lundberg and Ramachandran); existence and uniqueness for triangles, which Huang credits to [Lundberg and Ramachandran (2015)](https://doi.org/10.5186/aasfm.2015.4020); existence for regular polygons, which Huang credits to [Lundberg and Totik (2013)](https://doi.org/10.1007/s13324-012-0038-1); existence for convex kites and isosceles trapezoids (Huang, Theorems 1.1 and 1.2).
3. **Results used.** In non-strict form, the signs on the two side arcs in the unimodality lemma are the classical reflection (polarization) inequality ([Wolontis 1952](https://doi.org/10.2307/2372264); [Baernstein and Taylor 1976](https://doi.org/10.1215/S0012-7094-76-04322-2); [Brock and Solynin 2000](https://doi.org/10.1090/S0002-9947-99-02558-1); [Baernstein 2019](https://doi.org/10.1017/9781139020244); [Dubinin 2014](https://doi.org/10.1007/978-3-0348-0843-9)); the strict form used here is an elementary sharpening. The kernel is a multiple of the Poisson kernel of the upper half-plane, and the common multiplier is a standard device (see [Quah and Strulovici 2012](https://doi.org/10.3982/ECTA9869)). Potential theory and conformal mapping are taken from the books of Ransford, Saff and Totik, Garnett and Marshall, Pommerenke, and Driscoll and Trefethen (full references in the paper).
4. **This work** (2026-11-27 to 2026-11-29). The proof of Huang's Conjecture 1.5 under the standard reading, through the unimodality lemma, the rotational criterion and a separating-line argument, is by the author, with AI assistance as disclosed below: the literature searches, the numerical experiments, the drafting of the proof and the internal review were carried out with AI systems (Anthropic Claude models). For the single down-crossing in the middle of the arc, no source was found in the literature searches of 2026-11-28 and 2026-11-29; it may be folklore. The consequence for electrostatic skeletons is Huang's Theorem 1.4 applied to this result.
5. Disclosure: Human researcher assisted by AI systems during search, proof drafting, and verification. Internally audited and computationally verified, externally unrefereed.

## Files

| Path | Content |
| --- | --- |
| `paper.tex`, `paper.pdf` | the paper (amsart; 27 pages; built with Tectonic 0.17.0 on 2026-11-29; SHA-256 of `paper.tex` `e5c7e2e8d6a85c84…`, of `paper.pdf` `9ef469a05a7cadef…`) |
| `REPRODUCE.md` | exact commands, versions, runtimes and expected output |
| `proof/PROOF.md` | the supplementary proof document; the public copy is edited for wording only (no mathematical change, no quoted span changed), and the reviewed version is kept in a private archive (see `REPRODUCE.md`) |
| `proof/src/` | the copy of Huang's arXiv HTML (v1) and its text extract, used by the quotation check; omitted from the public copy (see `REPRODUCE.md`) |
| `proof/scripts/` | the quotation check and its archived passing output |
| `proof/prover/`, `proof/plans/P2/` | the numerical cross-checks, their archived outputs and the survey records |
| `proof/final-gate/` | the pre-release reruns from a fresh checkout and their comparison with the archives |
| `reruns/20261129-writer/` | reruns made while preparing this folder |
