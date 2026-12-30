# Is there more than one velocity population in MOO J1142+1527?

2026-12-29, clarified 2026-12-30 (definitions and caveats added; no numbers changed). Sample: 36 good-quality spec-z members, `delta_v_pec_nonrel_biweight`.

## Short answer

**There is no statistically significant evidence for more than one velocity population.** None of the five main tests is significant, and one Gaussian (intrinsic dispersion about 1380 km/s) describes the velocities well.

- **The peaks that came and went with bin size are what one population produces.** Simulated single-Gaussian clusters show them about as often.
- **This does not rule out a merger.** With 36 galaxies, two groups separated by 2000 km/s or less along the line of sight would almost always be missed using velocities alone. Tests that also use positions do better, but only if the groups are separated on the sky. A merger in the plane of the sky would not show up at all.
- **The West and Main X-ray clumps have consistent mean velocities.** The difference is +219 km/s, with a 95% range of -809 to +1279 km/s. Galaxies were assigned to the nearer clump (see West vs Main X-ray clump).
- **Two exploratory findings are worth following up, but neither shows two populations** (see Two exploratory findings):
  - Few members in the cluster core have velocities between -902 and +451 km/s. This was found after looking at the data and weakens under checks.
  - The BCG is offset by -993 +/- 304 km/s from the other members.

## Definitions

- **Members:** the 36 good-quality (Q not 1) pyrostat members. Velocities are relative to the biweight redshift, z = 1.1926. Positive means moving away from us.
- **X-ray clump centers:** the XMM fit positions in `profile_fitting/XMM/XMM_fit_paper_coords.csv`, about 33" apart.
  - Main: 11:42:47.44 +15:27:12.96
  - West: 11:42:45.22 +15:27:20.16
- **West and Main galaxies:** each of the 36 members goes with the nearer center, with no radius limit: 26 West, 10 Main. The 25" (Main) and 27" (West) circles used in the subgroup plots are a separate check.
- **Core:** the area within 55" of the Main X-ray center. This is **not** the size of the Main clump; it also contains the West center. The radius came from a search for the strongest velocity gap, described below.
- **Core velocity gap:** the shortage of core members with velocities between -902 and +451 km/s.
- **BCG comparison sample:** the other 35 good-quality members, at any distance from the center.

## What was done

The five main tests were chosen before any results were seen. None uses bins. Because five tests give five chances of a fluke, the last column corrects for that (Holm method).

| Test | Question | p | Corrected p |
|---|---|---|---|
| Anderson-Darling | Are the velocities non-Gaussian? | 0.73 | 1.00 |
| Hartigan dip | Is there more than one peak? | 0.67 | 1.00 |
| One vs two Gaussians | Do two populations fit better? | 0.59 | 1.00 |
| Dressler-Shectman (6 neighbors) | Do neighbors on the sky share unusual velocities? | 0.061 | 0.30 |
| West vs Main X-ray clump | Do their mean velocities differ? | 0.69 | 1.00 |

A small p (below 0.05) would mean the result is hard to get from one population. The Gaussian comparisons include each galaxy's redshift error.

![Velocity distribution](figures/velocity_distribution.png)

*Left: the 36 velocities without bins. Right: the same velocities with different bins; the apparent peaks move.*

## Why the trends changed with bin size

Histograms were made with bin widths from 100 to 1500 km/s and ten bin offsets each, for the real data and for 1000 simulated single-Gaussian clusters. A histogram counts as multi-peaked if a bin sits at least 2 galaxies below bins on both sides.

![Bin sweep](figures/bin_width_sweep.png)

With 500 km/s bins, 83% of single-population histograms look multi-peaked. Histogram peaks at this sample size are therefore not evidence of subgroups.

## The closest main test: Dressler-Shectman

At p = 0.061 this is the only main test near the usual threshold, but it is not stable:

- It depends on the number of neighbors: p = 0.06 for 6, but 0.12 to 0.81 for 4, 5 and 7 to 12. This is the bin-size problem in another form.
- Dropping one galaxy at a time moves p between 0.03 and 0.23. With all 51 members, including Q = 1, it is 0.52.
- The signal comes mainly from four galaxies near -1700 km/s (J114243.7p152719, J114243.8p152711, J114243.9p152702, J114244.2p152709). A clump at least this offset appears somewhere in 43% of random reshuffles.

## West vs Main X-ray clump: do their mean velocities differ?

If the two gas clumps are merging subclusters with their own galaxies, those galaxies could have different mean line-of-sight velocities.

### What was done

1. **Split the galaxies by position only.** Each of the 36 good-quality members went with the nearer XMM center. Velocities played no part, so the split could not be tuned to create a difference.
2. **Compared the mean velocities.** West minus Main is **+219 km/s**.

   | | Galaxies | Mean velocity | Standard deviation |
   |---|---|---|---|
   | West | 26 | +92 km/s | 1390 km/s |
   | Main | 10 | -127 km/s | 1580 km/s |

3. **Ran a two-sided permutation test on the difference in means.** The positions were kept fixed and the 36 velocities were shuffled among them 20,000 times. About 69% of shuffles gave a difference at least this large in either direction, so **p = 0.69**.
   - **Null hypothesis:** a galaxy's velocity is unrelated to which clump it is nearer, so West and Main galaxies are drawn from the same velocity distribution.
   - **Result:** the null hypothesis is **not rejected**. This does not prove that it is true.
4. **Estimated the uncertainty.** Resampling the galaxies within each group (a bootstrap) gives a 95% range of -809 to +1279 km/s, which includes zero.

### Did the way the galaxies were split matter?

| Version | West / Main | West minus Main | p |
|---|---|---|---|
| Nearer center, all members | 26 / 10 | +219 km/s | 0.69 |
| Nearer center, within 1' of Main | 14 / 9 | -17 km/s | 0.98 |
| 25" (Main) and 27" (West) circles | 13 / 5 | -301 km/s | 0.70 |

No. The sign even changes between versions, as expected if there is no measurable difference. The 2 galaxies in both circles were counted as Main. For the main split, the velocity spreads (permutation test, p = 0.61) and the overall distributions (Kolmogorov-Smirnov test, p = 0.75) do not differ significantly either. Dropping any one galaxy gives p between 0.46 and 0.96.

### What it cannot tell us

- **Smaller differences could be missed.** With only 10 Main galaxies, a true difference would need to be about 1400 km/s to be found 80% of the time.
- **Some galaxies are probably in the wrong group.** The centers are only 33" apart and some members are up to about 200" away, where "nearer center" means little. Mixing the groups would dilute a real difference.
- **It only sees line-of-sight motion.** Two clumps merging in the plane of the sky could have the same mean velocity.

The galaxies give no sign that West and Main move differently along the line of sight, but this does not show that the clumps have the same velocity or are not merging.

## Other checks (exploratory, not corrected for multiple tests)

| Check | Result |
|---|---|
| Skewness, kurtosis | p = 0.74, 0.34 |
| Silverman test for more than one peak | p = 0.13 |
| Largest velocity gap | p = 0.82 |
| BIC (lower is better), 1 / 2 / 3 Gaussians | 631 / 638 / 646 |
| Velocity gradient across the sky | p = 0.56 |
| Emission-line vs absorption-only galaxies (7 vs 12) | p = 0.42 |
| JWST vs ground-based (17 vs 19) | p = 0.76, so no sign of an offset between data sets |
| North and East regions | 2 and 3 galaxies: too few to test usefully |

## Two exploratory findings

These were not among the five main tests, so they are leads to follow up, not detections.

### 1. A possible velocity gap in the core

"The gap" means the shortage of galaxies with velocities between -902 and +451 km/s. It applies only to the core, not to the full sample.

Within 55" of the Main X-ray center, only 1 of 23 good-quality members lies between -902 and +451 km/s. The rest split into 10 below and 12 above, roughly -1400 and +1250 km/s. Across the full sample this is hidden by mid-velocity galaxies farther out.

![Core gap](figures/core_gap.png)

*Dotted line: 55". Shading: the gap. Two Q = 1 members lie beyond the right edge.*

**Where 55" comes from:** the innermost 10 to 30 galaxies were searched around three centers (Main X-ray, West X-ray, and the galaxy density center). The strongest gap was in the 23 galaxies nearest the Main X-ray center, and the 23rd is 54.6" out. The radius has no physical meaning.

This was noticed **after** looking at the results, so its p-value is optimistic. The p = 0.026 corrects for searching those radii and centers, but not for the choice to look for a gap at all. It is also fragile:

| Check | p |
|---|---|
| Good-quality members | 0.026 |
| Adding the Q = 1 members (one of the four inside 55" falls in the gap) | 0.11 |
| Without J114246.0p152725 (close pair, below) | 0.12 |
| Dropping any one galaxy | 0.01 to 0.13 |
| Shifting redshifts within their errors | 0.04 to 0.73, median 0.17 |
| Two Gaussians vs one, core only | 0.44 |

Several mid-velocity galaxies sit just outside 55", so the result depends on that radius.

**How to test it:** get new redshifts for galaxies within 55" of the Main X-ray center. The current galaxies suggested the gap, so they cannot also confirm it independently. New ones can, because the prediction is now fixed: few should fall between -902 and +451 km/s. A single Gaussian would put about 37% there, so finding none among 10 to 15 new cluster members there would be meaningful support (a chance of about 1% or less for one Gaussian).

### 2. The BCG is offset from the other members

The BCG (J114247.4p152711, z = 1.1859) is offset by **-993 +/- 304 km/s** (3.3 sigma, p = 0.001, not corrected for the number of exploratory checks).

- **Compared with:** the other 35 good-quality members, at any distance from the center. Q = 1 members are not included.
- **Offset:** the BCG is at -916 km/s and the biweight mean of the other 35 is about +77 km/s.
- **Error:** the uncertainty on that mean (about 290 km/s, from bootstrap resampling) combined with the BCG redshift error (about 96 km/s).
- **What it may mean:** the cluster may be unrelaxed. It is not proof of two populations.
- **How unusual it is:** the offset is 0.69 times the velocity dispersion. BCG offsets in nearby clusters follow a roughly exponential distribution with a scale of 0.39 dispersions ([Lauer et al. 2014](https://arxiv.org/abs/1407.2260)), so about 17% would be at least this large.

## What 36 galaxies could have found

Fake two-group clusters were run through the same tests to see how often each test finds the groups. "Found" means p < 0.05.

**Velocities only.** Each of 36 galaxies was randomly assigned to one of two Gaussian groups (split 50:50, 70:30 or 85:15), the groups were separated by a chosen velocity, and the real redshift errors were added. The total intrinsic dispersion was held at the observed 1377 km/s. Each setup was repeated 400 times. The rates below are for the one vs two Gaussians test.

**With positions.** The real galaxy positions were kept, and the West galaxies (nearer the West center) were shifted in velocity relative to the Main ones. The West vs Main test was then run, again 400 times per setup.

![Power](figures/power.png)

- **Velocities only:** separations up to 2000 km/s are found only about 4 to 13% of the time. A single population gives a false alarm 5% of the time, so this is barely better than chance. At 2000 km/s with a 50:50 split, each group has a dispersion of about 950 km/s, so the two blend into one broad hump. An 80% chance needs about 2500 km/s for equal groups, and more than 3000 km/s for an 85:15 split.
- **With positions:** a West-Main difference of about 1400 km/s would be found about 80% of the time (72% at 1250 km/s, 88% at 1500 km/s). Smaller differences are not excluded.
- **These two results do not conflict.** The second test does better because it is told which galaxies belong to which group. Its 80% is therefore a best case: it assumes the nearer clump is always the right one. If the groups overlap on the sky, the real chance is lower.
- **More redshifts help, but only for large separations.** At 2500 km/s with a 70:30 split, detection rises from about 45-50% with 36 galaxies to 88% with 75. At 2000 km/s it is still below 50% with 300.
- **The dip test is weak here.** It rarely detected any of the simulated mergers, so its null result adds little.

## How your recent changes affect this

- **Velocity formula:** no effect on the conclusion. The old and new offsets are almost exactly proportional, and these tests do not depend on scale. The old formula gives the same five results.
- **Removed duplicate:** no effect. Putting it back gives p = 0.055 to 0.87.
- **Good quality only:** no effect on the conclusion. All 51 members give p = 0.43 to 0.95.

## Close pair: checked, two separate galaxies

**J114246.0p152725** (Keck, Q = 3, z = 1.186) is 1.50" from **J114245.9p152725** (JWST grism, z = 1.1959). A second Keck/Gemini source was already matched to that JWST galaxy, and the matching allows one ground source per JWST source, so this one stayed. The redshifts differ by about 3 sigma, and Emily's check of the HST and IRAC ch2 images on 2026-12-30 shows two separate sources, so both stay in the sample. Removing J114246.0p152725 would not change the overall conclusion, though Dressler-Shectman would become p = 0.043 (0.22 after correction).

## Limits

- pyrostat already removed galaxies beyond 3 sigma, so a high-velocity group outside that range would not be in this sample. Three good-quality galaxies lie at z = 1.234 to 1.240, about +5700 to +6500 km/s.
- Slit and JWST coverage favor the core, which affects what the position tests can see.
- The biweight redshift (1.1926) still includes the removed duplicate. This shifts all velocities equally and does not affect the tests.

## Suggested wording for a paper

> We find no statistically significant evidence for multiple velocity populations among the 36 spectroscopic members (Anderson-Darling p = 0.73; one versus two Gaussians p = 0.59; Dressler-Shectman p = 0.06). Simulations show that, for this sample size, the velocity distribution alone is insensitive to line-of-sight separations below about 2000 km/s, so a merger is not excluded.

For the West vs Main comparison:

> We find no significant difference between the mean velocities of galaxies nearest the West and Main X-ray clumps (two-sided permutation test, p = 0.69).

## Reproducing this

Run these in order with the `MOO_1142` environment from this folder: `run_substructure_tests.py` (about 5 minutes), `core_velocity_gap.py` (about 2 minutes), `make_figures.py`. All numbers are in `results.json` and `core_gap.json`. The dip, mixture and Anderson-Darling code is checked against independent calculations in `tests/test_substructure_stats.py`.
