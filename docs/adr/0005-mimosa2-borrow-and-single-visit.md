# 0005. Borrowed controls for MIMOSA2, and a single-visit MIMOSA

Date: 2026-11-13. Status: stop rule fired on dev calibration (2026-11-13); `missing_control = "borrow"` withheld from v1.0.0 (user decision D8, 2026-12-26). `cj_mimosa()` ships in `"drop"` mode only, described as MIMOSA-like (user decision D9, 2026-12-26).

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

## Single-visit model (decided, implemented in `R/63_mimosa.R`)

`cj_mimosa()` follows the two-component model of Finak et al. (2014), read from the arXiv preprint 1208.5809
(a 2012 version; Web Appendices A and B, the MCMC details and the one-sided normalizing constant, were not
read). Per donor, a latent responder indicator with mixing weight `w`; a non-responder has one shared
proportion for both samples; a responder has its stimulated sample at a different level. The paper fits by
EM: E-step `w L1 / ((1 - w) L0 + w L1)`, closed-form `w`, numerical optimisation for the beta
hyperparameters.

The paper leaves three things open, and the user chose (2026-11-13):

| Choice | Decision | Deviation from the paper |
|---|---|---|
| C5a parametrisation and priors | Mean and precision per level, Gamma(11/4, 1/2) on each precision, Normal(1e-4, 5e-4) penalty on the difference of the two means, as in ADR 0004 | The paper's EM has no hyperpriors and uses beta shape parameters |
| C5b one-sided rule | Responder likelihood is 0 when the stimulated proportion is not above the control proportion | The paper constrains `p_s > p_u` with a normalizing constant |
| C5c q-values | Newton et al. (2004) within one fit (stimulation and parent population) | The paper cites Storey (2002) and does not give the procedure |

Levels: level 1 is the stimulated sample of a responder, level 2 is background. Components: R (`s` at
level 1, `u` at level 2) and NR (`s` and `u` pooled at level 2). Means are ordered by construction, as in
ADR 0004. Initialisation: donors with `n_s/N_s > n_u/N_u` start as responders. Stopping rule as ADR 0004.
Missing control: `"drop"` or `"borrow"` with the pool rule above. `control_source` is `"paired"` or
`"borrowed"`. A donor is left out with reason `"no control sample"` under `"drop"` and `"no control to
borrow"` under `"borrow"`. A donor has no pool when its `borrow_by` value is NA, when its group has no
control, or when the group's controls total 0 cells; controls with an NA `borrow_by` value feed no pool.

## Calibration (dev stop rule fired; withheld from v1.0.0)

Bar, fixed before any run and inherited from the marginal mode (C7): false-positive rate of rows with a
borrowed control at q < 0.01 at most that of paired rows + 0.05. TPR loss is reported, not bounded.
Dev seeds 1 to 10; held-out seeds 11 to 30, run once after the code and bar are frozen. Grid: the 24 marginal
cells plus cells for between-donor control SD, group size and the share of donors missing both controls (C6).
If more than 3 of the new cells fail the bar, stop and ask before changing C2.

**Dev result (2026-11-13, `runs/2026-11-13_*-dev/cells.tsv`):**
- `cj_mimosa2(missing_control = "borrow")`: **16 of 34 cells failed** the FPR bar (5 of the 10 new cells;
  largest FPR excess `+0.152`). Stop rule fired (>3 new cells failed).
- `cj_mimosa(missing_control = "borrow")`: **41 of 48 cells failed** the FPR bar (mean excess `+0.127`,
  largest excess `+0.288`).
- **Decision (2026-12-26, D8/D9):** Held-out seeds 11 to 30 were not run. `missing_control = "borrow"`
  is withheld from v1.0.0; `cj_mimosa2()` keeps `"drop"` and `"marginal"`, and `cj_mimosa()` keeps
  `"drop"` only and is documented as MIMOSA-like (not validated for parity against Bioconductor `MIMOSA`).
