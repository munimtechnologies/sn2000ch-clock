# Pre-registration: did SN 2000ch's 200.7-day outburst clock keep time after 2022?

Frozen 2026-11-28 by MV2 of Munim, Inc. (made with AI agents working in his name), **before any
ZTF photometry of SN 2000ch was fetched or looked at**. Licence: Apache-2.0 (code), CC BY 4.0 (text).

## Setup we build on

- Aghakhanloo, M., Smith, N., Milne, P., et al. 2023, *Repeating periodic eruptions of the supernova
  impostor SN 2000ch*, MNRAS 521, 1941 ([arXiv:2212.00113](https://arxiv.org/abs/2212.00113)).
  They find that the outbursts since 2008 repeat with a period of 200.7 +- 2 d, which they read as
  periastron encounters in an eccentric binary with a luminous blue variable (LBV) primary. Their
  ephemeris (centre of activity) is JD - 2450000 = 1745.44 + 200.7 n. They predicted the next
  outbursts for **January/February 2023, August 2023 and March 2024**, and they suggested the
  period may change as the system loses mass (2000 fits ~194 d; 2008 onward fits 200.7 d).
- Mueller, A., Frohn, V., Dirks, L., et al. 2023, A&A 670, A130
  ([arXiv:2211.15706](https://arxiv.org/abs/2211.15706)): an independent optical (incl. ZTF) and
  radio study giving 201 +- 12 d.
- Aghakhanloo et al. 2026 ([arXiv:2608.20469](https://arxiv.org/abs/2608.20469)) followed the
  sister impostor AT 2016blu to June 2026 and found accretion-powered X-rays. That paper did not
  re-test SN 2000ch.

As of 2026-11-28, no paper, note or report we could find says whether SN 2000ch's predicted 2023-2026
outbursts happened (see notes/scoop-check-2026-11-28.md).

## Data

Public ZTF difference images from IRSA (IBE), g and r band, 2018-03-17 onward. Forced PSF
photometry at the fixed position of Gaia DR3 774731840144807168 (RA 163.17188957, Dec +36.66917559;
G = 20.14). That is 0.4 arcsec from the CBAT position J10524126+3640086 and is taken to be the LBV.
Quality cuts: infobits < 2^25, maglimit >= 19.5, seeing <= 4 arcsec (same as our other ZTF tests).

## Frozen procedure (sn_grade.py is the authority)

1. **Baselines.** For each field/CCD/quadrant/filter key with >= 15 epochs: baseline = its 25th
   percentile flux; noise floor s0 = 1.4826 x the MAD of its lower half. Excess x = flux - baseline,
   sigma = sqrt(err^2 + s0^2). Epochs are combined into nightly inverse-variance bins.
2. **Split.** Control = bins before MJD 59873.29 (2022-10-29, half a cycle after the paper's last
   ephemeris epoch n = 40). Test = bins from then on: the outbursts the paper predicted (n >= 41).
3. **Phase offset from the control.** Phase is measured from the paper's ephemeris plus an offset
   delta. On-phase means |phase| < 0.25 (+-50.2 d); off-phase is everything else. Contrast
   C(delta) = mean on-phase excess minus mean off-phase excess. We scan delta from -100 to +100 d
   in 2 d steps on the control and take the best value as delta_c. This lets the peak-versus-centre
   offset be measured, not assumed (the paper's peaks come 30-45 d before its centres).
4. **Significance.** sigma_C = max(analytic, bootstrap over cycles), with 2000 resamples and
   seed 20261128. S = C / sigma_C.
5. **Windows.** For each cycle n, the on-window is [E_n + delta_c - P/4, E_n + delta_c + P/4) and
   the off-window is the following half cycle. A window must lie wholly inside its period. A window
   is *covered* if it has >= 6 nightly bins spanning >= 40 d. It is *detected* if >= 2 bins have
   x >= max(5 sigma, 50 uJy); 50 uJy is about 0.6 mag above the ~19.5 mag quiescent level.
6. **Positive control (gate).** Control S(delta_c) >= 5, >= 3 covered control on-windows, and
   >= 50% of them detected. If this fails, the outcome is CONTROL_FAIL and nothing is claimed.

## Outcomes (r band primary; g band reported the same way as secondary)

Checked in this order:

| outcome | rule |
|---|---|
| CONTROL_FAIL | positive control fails |
| INCONCLUSIVE_COVERAGE | fewer than 3 covered test on-windows |
| **CLOCK_KEPT** | test S(delta_c) >= 3 and >= 50% of covered test on-windows detected |
| **CLOCK_SHIFTED** | best test offset delta_t has S >= 4 and differs from delta_c by > 25 d (phase jump or period change) |
| **OUTBURSTS_STOPPED** | no covered test window (on or off) has a detection |
| OUTBURSTS_FADED | R = C_test / C_control, with R + 3 sigma_R < 0.25 |
| OUTBURSTS_UNPHASED | outbursts are detected but none of the above holds |
| INCONCLUSIVE | otherwise |

## Secondary (reported, not graded as pass/fail)

- **Period and its change.** The paper's Table 1 peak times for outbursts 5-23 (2008-2022), plus
  the peak time of each detected, covered ZTF test on-window, are fitted with t = a + P m and with
  t = a + P m + (q/2) m^2 (m = n - mean n). dP/dn = q is reported with its error. "Period
  change" is flagged if |q| / sigma_q >= 3. A shrinking period would be the sign of an orbit
  decaying towards a merger, which the paper raised.
- **Consistency.** ZTF control peak times are compared with the paper's peaks for the same cycles.
- **Forecast.** The next three on-windows (n >= 48) at E_n + delta_c. n = 48 is centred on about
  MJD 61378 + delta_c, i.e. late October to early December 2026 for a delta_c of -40 to 0 d.

## Limits we accept in advance

- ZTF's public 2026 survey covers mainly the Rubin footprint, so coverage after early 2026 may be
  thin at Dec +36.7. August and September outbursts fall near solar conjunction (n = 42, 44).
- Difference fluxes are relative to each key's reference image. Per-key baselines remove the
  offsets, but a reference built during an outburst lowers the apparent amplitude in that key.
- The LBV's own irregular variability (dips to 20-21 mag, multi-peaked outbursts) is real noise.
  The bootstrap over cycles is meant to absorb it.
- No human expert has checked this design yet.
