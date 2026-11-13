# 0005. Borrowed controls for MIMOSA2, and a single-visit MIMOSA

Date: 2026-11-13. Status: accepted (choices C1 to C7 approved by the user, 2026-11-13); calibration pending.

## Context

`cj_mimosa2(missing_control = "marginal")` (ADR 0004) keeps a donor with one missing control by using the
donor's other control. It excludes a donor with both controls missing, and it needs a baseline visit.
The user wants donors with missing unstimulated controls to stay in, by borrowing controls from other
samples of the same study arm or timepoint, and a single-visit model for designs without a baseline.

## Licence check (plan step 1)

MIMOSA (Finak et al. 2014; Bioconductor, maintainer Greg Finak) is listed as Artistic-2.0 in early releases
and as MIT + file LICENSE in releases 1.36 and 1.37 (Bioconductor mirror pages, checked 2026-11-13; the
pages disagree on whether the package is still in the current release, so the current DESCRIPTION was not
read). Both licences allow a reimplementation. The single-visit model is written fresh from the paper
(Finak et al. 2014, *Biostatistics* 15(1):87-101), and no MIMOSA code is used.

## Borrow mode (decided)

`cj_mimosa2(missing_control = "borrow", borrow_by = <samples columns>)`.

| Choice | Decision | Source |
|---|---|---|
| C1 estimate | Pooled counts: the positive counts of the pool are summed. | user |
| C2 weight | Full pooled total: the borrowed sample carries the sum of the pool's totals. | user |
| C3 grouping | No default. `borrow_by` is required. | user |
| C4 own samples | Included. | user |

**Pool.** For a missing follow-up control, the pool is every control sample of the same parent population at
the follow-up visit whose `borrow_by` values equal those of the donor's stimulated sample. For a missing
baseline control, the same at the baseline visit. A control shared by several stimulations counts once.

**C4 has no effect here.** A donor whose control is missing at a visit has no own control at that visit, so
"include own samples" and "exclude own samples" give the same pool. The two choices differ only for a pool
that spans visits, which this mode does not use.

**Both controls missing** enters (it is excluded under `"marginal"`). A donor missing a stimulated sample,
or whose group has no control to borrow, is excluded with the reasons `no stimulated sample at baseline`
and `no control to borrow`.

**Risk.** C2 makes a borrowed control look as certain as a whole group of controls, so its background is
treated as known. If donors differ in background (between-donor SD), borrowed calls can be too confident.
The calibration grid therefore varies the between-donor control SD and the group size.

`scores$control_source` is `"paired"`, `"borrowed: u1"`, `"borrowed: u0"` or `"borrowed: u1, u0"`.
`Nu1` and `Nu0` hold the borrowed totals.

## Single-visit model (decided, to be written)

`cj_mimosa()` is the two-sample MIMOSA of Finak et al. (2014): one stimulated and one control sample per
donor at one visit, a responder component (stimulated proportion above control) and a non-responder
component (one shared proportion), beta-binomial likelihoods, EM to the posterior mode, q-values of Newton
et al. (2004). It will have `missing_control = c("drop", "borrow")` with the same pool rule. Spec details
(priors, parametrisation) are written into this ADR before the code.

## Calibration (decided, pending)

Bar, fixed before any run and inherited from the marginal mode (C7): false-positive rate of rows with a
borrowed control at q < 0.01 at most that of paired rows + 0.05. TPR loss is reported, not bounded.
Dev seeds 1 to 10; held-out seeds 11 to 30, run once after the code and bar are frozen. Grid: the 24 marginal
cells plus cells for between-donor control SD, group size and the share of donors missing both controls (C6).
If more than 3 of the new cells fail the bar, stop and ask before changing C2.
