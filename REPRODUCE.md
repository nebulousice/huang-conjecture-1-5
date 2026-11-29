# Reproducing "Huang's Conjecture 1.5 on strict descent for convex polygons"

Disclosure: Human researcher assisted by AI systems during search, proof drafting, and verification. Internally audited and computationally verified, externally unrefereed.

The proof is by hand and has **no computational step**, so there is no certificate to reproduce. What can be rerun is:

1. the mechanical quotation check of the supplementary proof document against the copy of the source (byte-exact reproduction);
2. the numerical cross-checks (status: numerical; evidence only);
3. the build of the paper.

All paths below are relative to the folder that holds this file. The commands were rerun on 2026-11-29 from this folder; their outputs are in `reruns/20261129-writer/`.

## Versions

| Tool | Version | Used for |
| --- | --- | --- |
| Python | 3.12.10 | all scripts (run with `-I`) |
| numpy | 2.5.5 | numerical checks, survey totals |
| scipy | 1.18.1 | installed in the recorded environment (`proof/prover/versions.txt`) |
| mpmath | 1.3.0 | 40-digit check of the kernel formula |
| sympy | 1.14.0 | exact polynomial identities |
| python-flint | 0.7.1 | recorded for the survey environment (`proof/plans/P2/versions.txt`); not needed for the commands below |
| Tectonic | 0.17.0 (XeTeX) | building `paper.pdf` |
| Platform of the reruns | Windows 11 Home, Git Bash | |

The quotation check needs only the Python standard library.

## Line endings (read before comparing hashes)

`proof/PROOF.md` has **LF** line endings (index and working tree). Two versions of it exist. The reviewed version has the SHA-256 recorded in `proof/scripts/out/2026-11-29-pass/MANIFEST.txt`; it is kept in a private archive. The public copy is edited for wording only: internal labels, paths of files outside the repository and process notes were removed or reworded, and no mathematical statement, no quoted span and no line break was changed. Their SHA-256 values are

```
d5f6d27a3be6e6fbb01cbc3f80254bac3863478d94ef58b197c385a9aa95c49c  proof/PROOF.md (reviewed version)
fb5ee4f9fc14fdd9d6b0c13fa041e77a3af6006a51c09cc0a44260516bb569dd  proof/PROOF.md (public copy)
```

The quotation check gives the same output on both versions: rerun on the public copy on 2026-11-29, it reproduced the archived output byte for byte. A checkout that converts the file to CRLF gives `6e6ee17842543799c5c6c3d8a5fb13b83cf3e8a247170729cc26379f7e1350b2` (reviewed version) or `1a74ed72ae9cff0052209424373448777dbe7ff411949b942179660017257589` (public copy) instead, although the quotation check output is unchanged (checked in an independent audit for the reviewed version, and on 2026-11-29 for the public copy: byte-identical to the archive). The file `.gitattributes` in this folder marks `proof/**` and `reruns/**` as `-text`, so Git keeps these files byte-exact on every platform. The quotation check writes LF line endings on every platform. The numerical scripts write the platform's line endings, so their outputs match the archives "line endings aside".

## 1. Quotation check (byte-exact)

**Source copy.** The check reads `proof/src/huang.html` and `proof/src/huang.txt`, a copy of the arXiv HTML rendering of L. Huang, arXiv:2604.03861v1, fetched 2026-11-28, and its text extract. The source is under the arXiv.org perpetual non-exclusive license (`huang.txt` line 38), which does not permit redistribution, so a public copy of this folder omits both files. To rerun the check, obtain the HTML rendering of version 1 from https://arxiv.org/html/2604.03861v1 and compare its SHA-256 with the expected values:

```
0170d6bee1270b193fcb0d41ef6f43ef02cbc1623c3578051dd7100c525fb660  proof/src/huang.html
5b30af5185489eb8241fd6834042a92fea5239dc2e93eee0850a65061f4c9fe1  proof/src/huang.txt
```

A fresh download may differ byte-wise if arXiv has regenerated its HTML. The text extract `huang.txt` was made from the HTML when the copy was fetched; the extraction script is not part of this folder, so a byte-exact rerun needs the archived `huang.txt` (available from the author on request) or an extract with the hash above.

Run in `proof/` (the script prints the command it was given in its first line, so run it from this folder with exactly these arguments):

```
cd proof
python -I scripts/quote_check.py PROOF.md src/huang.txt src/huang.html > ../reruns/quote_check.out
cmp ../reruns/quote_check.out scripts/out/2026-11-29-pass/quote_check.out && echo IDENTICAL
```

Expected: no output from `cmp`, then `IDENTICAL`. The last two lines of the output are

```
SUMMARY MATCH=144 MATCH-HTML=1 NOT-A-QUOTATION=114 UNEXPLAINED=0
# exit status 0
```

and its SHA-256 is `dd014840a4fe074df621f63de49bd79fe85e683b181c44219899366cd46febeb`. Runtime: about 1 second. Input hashes are in `proof/scripts/out/2026-11-29-pass/MANIFEST.txt` (its hash of `PROOF.md` is that of the reviewed version; script `b26330ae…0306`, `src/huang.txt` `5b30af51…4fe1`, `src/huang.html` `0170d6be…b660`).

## 2. Numerical cross-checks (status: numerical)

These are floating-point experiments (one exact polynomial computation among them), each by one implementation. No step of the proof depends on them.

### K1–K6

```
cd proof/prover
python -I kernel_check.py > kernel_check.rerun.txt
```

Runtime: about 3.5 minutes (203 s in the rerun of 2026-11-29; 3 min 25 s in the pre-release rerun from a fresh checkout). Expected: the same text as `proof/prover/kernel_check_out.txt` (line endings aside; the archive has an extra last line `exit=0`, added by the shell that ran it). The decisive lines are

```
K6  ok    triangles (apex angle pi/3 .. 0.97 pi): 18 triangles, panel charges all positive in 16, 229 points of S_ij found on circles about the apex, 0 RSD failures; NOT APPLICABLE to 2 triangle(s): the panel solve did not give a positive measure
ALL CHECKS PASS
```

with K1 maximal relative error `7.06e-42`, K2 identically 0, K3 case counts `[3078, 13844, 3078]`, and K4 `0` failures on 5,346 circles (9 generated measures violating hypothesis (N) skipped).

### Earlier unimodality check

```
cd proof/plans/P2
python -I lemma_u_check.py > lemma_u_check.rerun.txt
```

Runtime: about 6 seconds. Expected: identical to `proof/plans/P2/lemma_u_check_out.txt` (line endings aside), three lines:

```
1  kernel: max of N/((1-cos tau) cosh s) over 800 random (delta, theta) x grid = -1.881e-13  (claim: < 0)
2  Lemma U: 4800 circles, 600 random measures (1..6 atoms, radii 1e-3..1e3, half the atoms on the wedge edges, delta up to pi - 1e-3): 0 circles without exactly one sign change in (pi, pi+delta)
3  (k' + lambda k) D^2 - [cosh s (cos t + lambda sin t) - 1 - lambda sin t cos t] = 0 ; A - 1 - lambda sin cos - (1 - cos)(lambda sin - 1) = 0
```

### Survey totals

```
cd proof/plans/P2
python -I summarize.py run2_part1/survey_s*.jsonl survey_p2_s*.jsonl > summary.rerun.txt
```

Runtime: about 2 seconds. Expected: identical to `proof/plans/P2/summary.txt` (line endings aside), including

```
TOTAL {'shapes': 4822, 'err': 0, 'pairs': 10408, 'adj': 9098, 'a2err': 0, 'rsdA': 0, 'zc_bad': 1, 'chi_neg': 0, 'B': 1280, 'rsdB': 0, 'upB_bad': 36, 'Berr': 0}
FLAGS: 37
```

This aggregates the archived survey records; it does **not** rerun the survey. The survey script `proof/plans/P2/rsd_survey.py` is included for reference only: it imports `sc_ext` (from the original `scripts/` folder) and `shapes` (from the original `plans/P1/`), which are not in this folder, so it does not run from here. The 37 flags are explained in `proof/plans/P2/LAB.md` §6 (1 level of the first implementation, refined to exactly one zero; 36 circles of the second implementation, grid artefacts of its 360-point arc).

### Comparison already made

`proof/final-gate/20261129T042819Z/COMPARE_WITH_ARCHIVE.txt` records the pre-release reruns from a fresh checkout (2026-11-29): quotation check byte-identical; the three numerical commands identical to their archives, line endings aside. `reruns/20261129-writer/timing.txt` records the reruns made from this folder, with the same result:

```
quote_check: identical to archive
lemma_u_check: identical to archive (line endings aside)
summarize: identical to archive (line endings aside)
kernel_check: identical to archive (line endings aside; archive has an extra exit=0 line)
```

## 3. Building the paper

```
tectonic -X compile paper.tex
```

(Tectonic 0.17.0; on the build machine the binary was invoked by its full path.) Expected: `paper.pdf`, 27 pages, with no errors, no undefined references or citations, and no overfull or underfull box warnings. Tectonic may print a harmless `Fontconfig error: Cannot load default config file` on Windows. Runtime: a few seconds once the Tectonic bundle is cached (the first run downloads the TeX bundle). `latexmk -pdf paper.tex` with a TeX Live installation should also work (the paper uses only `amsart` and standard packages), but it was not tried.

The build of 2026-11-29 (after the pre-release audit fixes, the outside-model cross-check fixes and the wording edits of the public copy) gave:

```
e5c7e2e8d6a85c84931165f0b344c57208419012b94ba1a3c2d6cefbfb8f109a  paper.tex
9ef469a05a7cadefff93cf88d47f2e8fd0554fc2fda94389bc095a7c3f1d4c65  paper.pdf
```

Tectonic output is not byte-reproducible (it embeds a timestamp), so compare the text of the PDF (for example with `pdftotext`), not its hash.

## What is not reproduced here

- No certificate exists, because the proof has no computational step.
- No Lean build: nothing is formalized.
- The survey itself (`rsd_survey.py`) is not rerun; only its totals are recomputed from the archived records.
