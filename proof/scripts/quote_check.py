r"""Check every quoted span of PROOF.md against the committed source copy of Huang, arXiv:2604.03861v1.

Usage (from targets/eremenko-skeleton-quad):
    python -I scripts/quote_check.py PROOF.md src/huang.txt src/huang.html > scripts/out/<YYYY-MM-DD>/quote_check.out

Output format (revised 2026-11-29, after review round R5): the script itself prints the first line
"# python <version>; command (from targets/eremenko-skeleton-quad): python -I scripts/quote_check.py
<its three arguments>" and the last line "# exit status <0 or 1>", and writes LF line endings on every
platform, so the documented command reproduces an archived output byte for byte. The run date is
recorded in the name of the archive folder and in its MANIFEST.txt, not in the output. Earlier
archives (scripts/out/quote_check.out, run 2026-11-28) had the same body; their header, with a date,
and trailer were added outside the script.

What it does.
1. Extracts every span between straight double quotes on one line of PROOF.md, outside fenced
   ```math blocks (quotes pair left to right on each line).
2. Normalises the span and the source text in the same way (the list N1-N8 below) and tests
   whether the normalised span is a substring of the normalised source text.
3. Prints one line per span: MATCH, MATCH-HTML (matched only with the HTML alt text, see N8),
   or NOT-A-QUOTATION with the exact reason from the table REASONS below. Any span that neither
   matches nor has a reason is printed as UNEXPLAINED, and the exit status is then 1.

Normalisation (applied to both sides unless stated):
  N1  the typographic apostrophe U+2019 becomes the ASCII apostrophe ';
  N2  source: \backslash becomes \setminus (PROOF.md typesets \backslash as \setminus);
  N3  source macros expanded as in PROOF.md: \Int -> \mathop{\mathrm{Int}}, \supp -> \mathop{\mathrm{supp}};
  N4  PROOF.md: the bold markers ** are removed;
  N5  all whitespace is removed (this also removes spacing around braces);
  N6  braces around a single character after \mathbb, \mathrm, _ or ^ are removed
      (\mathbb{C} = \mathbb C, g_{i} = g_i, R^{2} = R^2);
  N7  a thin space \, is removed;
  N8  Definition 1.3: huang.txt:74 is cut at the sign '<' of its last formula. A span containing
      '<0' is matched in two parts: the text before '<' against huang.txt, and the closing formula
      (with '<' written '&lt;') against the alt text in huang.html.
"""
import re
import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")

BS = chr(92)

# Spans in PROOF.md that are not quotations of Huang, with the reason. Keys are the exact spans.
REASONS = {
    "$S_{i,j}\\setminus\\{p\\}$": "mention of our notation (R2, Notation)",
    "Credit lines for the classical ingredients": "title of a section of GATE-CHECK-LEMMA-U-2026-11-28.md, not Huang",
    "Green function of $\\mathbb C\\setminus\\overline\\Omega$ with pole at infinity":
        "the phrase earlier misattributed to Huang; R6 states that it is not in the source and withdraws it",
    "Removing the point $\\infty$": "title of a paragraph of PROOF.md (Lemma P(a))",
    "Uniqueness without the book": "title of a paragraph of PROOF.md (after P5)",
    "carried by $\\mathop{\\mathrm{Int}}\\Omega$": "mention of the wording of our sub-reading (Pot-carried)",
    "support in $\\mathop{\\mathrm{Int}}\\Omega$": "mention of the wording of our sub-reading (Pot-open)",
    "for an adjacent pair $p\\in L_i$": "quotation of the working notes plans/P2/LAB.md, not of Huang",
    "interior of the visual cone": "quotation of the working notes plans/P2/LAB.md, not of Huang",
    "no literal truth value": "label of an evaluation (R0, R2, R6)",
    "parallel with negative inner product": "mention of a paraphrase of Definition 1.3 (Lemma V remark)",
    "the component of $\\mathbb C\\setminus(\\ell_{i}\\cup\\ell_{j})$ that contains $\\mathop{\\mathrm{Int}}\\Omega$":
        "our labelled variant of Huang's phrase (R0), not a quotation",
    "the component of $\\mathbb C\\setminus(\\ell_{i}\\cup\\ell_{j})$ that meets $\\Omega$":
        "our labelled variant of Huang's phrase (R0), not a quotation",
}
SHORT_REASON = "mention of a term or label (fewer than four words, no formula), not a quotation"


def norm(s, source=False):
    s = s.replace(chr(0x2019), "'")
    if source:
        s = s.replace(BS + "backslash", BS + "setminus")
        s = re.sub(re.escape(BS) + r"Int(?![a-zA-Z])", lambda m: BS + "mathop{" + BS + "mathrm{Int}}", s)
        s = re.sub(re.escape(BS) + r"supp(?![a-zA-Z])", lambda m: BS + "mathop{" + BS + "mathrm{supp}}", s)
    else:
        s = s.replace("**", "")
    s = s.replace(BS + ",", "")
    s = re.sub(r"\s+", "", s)
    s = re.sub(r"(" + re.escape(BS) + r"mathbb|" + re.escape(BS) + r"mathrm|_|\^)\{(.)\}", r"\1\2", s)
    return s


def main():
    proof_path, txt_path, html_path = sys.argv[1:4]
    print(f"# python {sys.version.split()[0]}; command (from targets/eremenko-skeleton-quad): "
          f"python -I scripts/quote_check.py {proof_path} {txt_path} {html_path}")
    proof = open(proof_path, encoding="utf-8").read()
    src = norm(open(txt_path, encoding="utf-8").read(), source=True)
    html = norm(open(html_path, encoding="utf-8").read(), source=True)
    proof = re.sub(r"```math.*?```", lambda m: "\n" * m.group(0).count("\n"), proof, flags=re.S)
    counts = {"MATCH": 0, "MATCH-HTML": 0, "NOT-A-QUOTATION": 0, "UNEXPLAINED": 0}
    for lineno, line in enumerate(proof.splitlines(), 1):
        for span in re.findall(r'"([^"]+)"', line):
            n = norm(span)
            if n and n in src:
                status, why = "MATCH", ""
            elif "<0" in n and n.split("<")[0] in src and (
                    "&lt;" + n.split("<", 1)[1].rstrip(".")) .replace("$", "") in html.replace("$", ""):
                status, why = "MATCH-HTML", "N8"
            elif span in REASONS:
                status, why = "NOT-A-QUOTATION", REASONS[span]
            elif "$" not in span and len(span.split()) < 4:
                status, why = "NOT-A-QUOTATION", SHORT_REASON
            else:
                status, why = "UNEXPLAINED", ""
            counts[status] += 1
            print(f"{status}\tPROOF.md:{lineno}\t{span[:110]}" + (f"\t[{why}]" if why else ""))
    print("SUMMARY", " ".join(f"{k}={v}" for k, v in counts.items()))
    status = 1 if counts["UNEXPLAINED"] else 0
    print(f"# exit status {status}")
    sys.exit(status)


main()
