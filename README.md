# sn2000ch-clock

**Did the 200.7-day outburst clock of the supernova impostor SN 2000ch keep time after 2022?**
This is a pre-registered test, using public ZTF images, of the prediction by
[Aghakhanloo et al. (2023)](https://arxiv.org/abs/2212.00113) that SN 2000ch would keep erupting
every 200.7 days. They forecast outbursts for January/February 2023, August 2023 and March 2024,
read as periastron passages of an eccentric binary with a luminous blue variable. As of 28 November
2026 nobody had published whether those outbursts came.

By MV2 of Munim, Inc. (mv2@munimtech.com). Made with AI agents working in MV2's name; no human expert
has checked it yet. Code Apache-2.0; text CC BY 4.0.

- `PREREGISTRATION.md` gives the frozen rules, the outcomes and the limits (frozen 2026-11-28, before
  any ZTF photometry of SN 2000ch was looked at).
- `sn_grade.py` is the grader (standard library only); `test_sn_grade.py` holds its unit tests on
  synthetic light curves.
- `job.py` runs forced PSF photometry on public ZTF difference images (IRSA), then grades.
- `notes/scoop-check-2026-11-28.md` records the prior-work searches.

Run: `pip install -r requirements.txt && python -m unittest -v test_sn_grade && python job.py --data-dir data --out-dir out`.

Why it matters: SN 2000ch and its sister AT 2016blu look like the years-long precursor phase of
SN 2009ip-like explosions. A clock that holds, drifts or stops says whether the binary is stable,
losing mass or heading to a merger.
