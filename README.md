# 56 different 646-word constant-weight codes

This is a research snapshot for the binary constant-weight problem A(32,12,15), not a record claim. Each construction has 646 distinct 32-bit words, exactly 15 ones per word, and minimum pairwise Hamming distance 12. **646 is already a public lower bound**: see [Brouwer's table](https://aeb.win.tue.nl/codes/Andw.html#d12), which credits Curtis Doering, and [Apple Lamps' construction and notes](https://applelamps.github.io/codeword-research/). Nothing here establishes a global upper bound, and we found no 647 or 648 construction.

## What is included

- `codes/`: 56 verified search outputs from our archived hex files, after deduplication and removal of stored public references and alignments. One word per line, unsigned hexadecimal. `main.hex` is the principal anchor; `far40.hex` is 40 replacements away from it.
- `index.tsv`: origin batch, overlap with the main anchor expressed as replacements, full pair-distance histogram, and SHA-256 for each exported file. All 56 histograms differ, so none of these 56 codes can be a coordinate permutation of another. This is an **internal comparison**, not a claim that all 56 are previously unpublished or inequivalent to all published constructions.
- `verify.py`: standard-library Python verifier. `python verify.py` checks all 208,335 pairs in each file, as well as length, weight, multiplicity, file hashes and spectra. Use Python 3.10+.
- `certificates/`: the 773- and 921-word pools and exact integer-checkable certificates. Run `python verify.py --certificates`; no solver or third-party package is required. These are bounds on the supplied finite pools only.
- `radius13/`: search sources for the all-weight-15 13-deletion exclusion at `far40.hex`. See the notes below; this is a larger computation than checking the two pool certificates.

## What we learned

| Search | Verified outcome | Scope |
|---|---|---|
| Recombine two 646s | 699 distinct words; 593 shared, 53 unique per side. A size-53 matching in the bipartite conflict graph proves the optimum is 646. | Those two codeword sets only. |
| Pay for shared blockers | Releasing sets of old words and pooling compatible entrants found 16-for-16 and other equal-size exchanges. | Equal-size moves, no 647. |
| Walk across equal-size solutions | The last rolling batch found 32 distinct 646s at 11–40 swaps from the main anchor; 3 more came from the preceding 8/9/10-swap batch. The 733 pool grew to 773, with 8 of the 40 extra words also absent from the earlier 2,158-word mixed pool. | Exactly 646 in the 773 pool, even with arbitrary recombination. The 2,158 mixed pool is not certified to have maximum 646. |
| Replace up to 13 words at the 40-swap anchor | No positive exchange, after scanning all 565,722,720 weight-15 words. A hypothetical 647 shares at most 632 words with this anchor. | Single fixed anchor. A separate earlier run excluded 12 or fewer deletions at the main anchor. |
| Two out-of-slice words | In `far40.hex`, all 58 non-multiple-of-four distances involve the same word, `2D3D740C`. A 921-word pool was built to favor two different outside-slice words. Its exact optimum is 646, and every 646 in it uses at most one outside-slice word. | Not an impossibility theorem for two such words elsewhere. |
| Alternative 643 route | For one 643 seed, no gain with at most 10 deletions in the full space, or 16 deletions in the specific 24,256-word translated pool. | Different seed; the 16-deletion result is not full-space. |

A blocker is an old codeword at Hamming distance below 12 from a proposed entrant. A compatible set of entrants gains its count minus the size of the union of its blocker sets. That shared cost, not the sum of their individual degrees, is the useful quantity. Rolling from one verified 646 to another changes the blockers enough to admit words missed at the original anchor.

### Exact search at the 40-swap anchor

Run `bash radius13/run.sh` from the unpacked directory on x86-64 Linux with GCC, OpenMP and AVX-512 VPOPCNTDQ. It writes compiled programs and a large intermediate into `radius13/`. This is separate from the portable Python verifier. The scan keeps 4,431,170 non-anchor words with 13 or fewer blockers. An inclusion-minimal profitable compatible entrant set has one more word than blockers; after fixing one entrant as a root, Hall's condition yields a matching from its other entrants to the blocker set. Matching search covers roots whose maximum degree is at most 11. For degree-12 roots the number of eligible peers for a single shared extra blocker is at most 7, and for degree-13 roots it is at most 6; either is too few. The bound only excludes improvements close to this anchor.

## Suggested citation and next step

Credit the public 646 references and identify this artifact as a collaborative search snapshot, not a new lower bound. For follow-up, change the entrant structure or start from another strong anchor; simply re-solving the same finite pools cannot help.
