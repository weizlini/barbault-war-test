# Handoff: astrology-statistics research method

From the barbault-war-test project (github.com/weizlini/barbault-war-test), for
a new, similar project. Read this first in the new session.

## What the old project did

It tested ten mundane-astrology claims about war against public conflict data,
each with a hypothesis locked in git before any test. **All ten were null.**
The few nominal exploratory hits each failed when replicated on independent data,
came from one era only, or pointed the wrong way. The method is what carries
over to the new project.

| # | Claim | Data | Primary p |
|---|---|---|---|
| 1 | Mars–Pluto hard aspects → violence surges | UCDP GED daily | 0.19 |
| 2 | Mars–Pluto → dispute starts | COW MID | 0.89 |
| 3 | Barbault Cyclic Index → conflict starts | Brecke 1400–1899 | 0.54 |
| 4 | Bonatti: no war endings while Mars is retrograde | COW wars | 0.61 |
| 5 | Endings pile up after Mars stations direct (replication) | UCDP termination | 0.45 |
| 6 | Saturn–Pluto hard aspects → conflict | Brecke | 0.60 |
| 7 | Mars angular lines of the Aries ingress → event locations | UCDP GED coordinates | 0.58 |
| 8 | Enemy's Ascendant in a national chart's 7th/12th house | MID + 149 national charts | 0.77 |
| 9 | Transits to national charts predict dispute months (out-of-sample) | MID country-month panel | 0.20 |
| 10 | Bonatti as written: Mars retrograde at the Aries ingress | MID / UCDP endings | 0.91 |

## The workflow (the user expects this)

1. **One folder per conjecture.** It holds `HYPOTHESIS.txt`, the test script,
   the output CSVs and `observations.txt`.
2. **Lock first.** Write `HYPOTHESIS.txt` with:
   - the source of the claim
   - exact definitions
   - one PRIMARY test and its pass rule (direction AND p below a
     Bonferroni-corrected threshold)
   - a SECONDARY test
   - an EXPLORATORY list, with a count of the comparisons
   - any base rates, computed from the ephemeris only

   Commit it on its own, then merge and push before any script exists, so git
   proves the timing. Disclose any earlier exposure to the same data.
3. **Changing the plan.** Before any run, write `HYPOTHESIS_v2.txt` stating what
   changed and why, and keep v1 unchanged. After a run, record changes only in
   `observations.txt`.
4. **Results.** Put them on a short-lived branch, then fast-forward merge to main,
   delete the branch and push. **Merge, push and commit only when the user asks.**
   The user often says "Merge and push" or "Commit and push".
5. **`observations.txt`.** Include:
   - the verdict
   - every number
   - the checks done (validate charts against known published charts, check base
     rates)
   - caveats
   - the running tally of locked tests
6. **Replicate leads.** Test any exploratory lead on independent data before
   believing it.

## Statistical toolkit that worked

- **Circular-shift permutation test** for daily or monthly series. Shift the
  outcome series against the astro mask with a minimum shift (30 days, 365 days
  or 10 years). This keeps autocorrelation intact. Use FFT for the speed.
- **Window reassignment:** move the same window lengths to random other years,
  keeping the season (as in the Bonatti ingress test).
- **Clustered spatial data:** rotate each year's lines by a random longitude. The
  effective sample is the number of years, not the number of events.
- **Natal specificity:** swap charts between countries as the null. This cancels
  sky-wide effects.
- **Panels:** fit a baseline model, then test whether astro features improve
  out-of-sample log loss (train on early years, test on late ones) against the
  chart-swap null.
- **Repeated pairs:** use pairs, not events, as the unit (for example
  Israel–Syria), and shuffle within each host.
- **Multiple testing:** Bonferroni across locked primaries (0.05/k). State the
  number of exploratory comparisons so readers know how many chance hits to
  expect.

## Technical gotchas

- **pyswisseph** with the Moshier ephemeris (`swe.FLG_MOSEPH`), no ephemeris files
  needed. Use daily positions at 12:00 UT. Retrograde is speed < 0 with
  `FLG_SPEED`. `houses_ex(jd, lat, lon, b"P")` gives Placidus houses.
- **Environment:** the venv has numpy, pandas 3 and pyswisseph only. **There is no
  scipy, sklearn or statsmodels**, so write logistic regression as numpy
  IRLS/Newton.
- **Spreadsheets:** pandas 3 needs `python-calamine` to read `.xls`, and
  `engine="calamine"` for `.xlsx` (openpyxl isn't installed).
- **Git LFS** for zip, xls, xlsx and dta. GitHub's limit is 100 MB per file, so
  git-ignore huge extracted CSVs.
- **Interactive git flags** (`-i`) don't work in this environment.
- **Downloaded data:** use `python -I`, and keep each download in its own folder.
- **JavaScript pages** (shared Gemini and ChatGPT chats) need the built-in
  browser, not a web fetch.

## Reusable code in barbault-war-test

- `aries-ingress-mars-lines/aries_ingress_mars_lines_test.py`: `sun_crossing(year,
  target)` gives exact ingress times, plus the hour-angle maths for planetary
  angular lines.
- `bonatti-ingress-retrograde/bonatti_ingress_test.py`: `next_direct(jd)` finds
  Mars stations, plus the window-reassignment null.
- `war-ending-dates/mars_retrograde_endings_test.py`: the circular-shift
  mask-sum test.
- `national-chart-enemy-houses/enemy_houses_test.py`: chart computation and
  house placement, validated against the Sibly USA and India 1947 charts.
- `national-chart-transits/transit_panel_test.py`: monthly transit features,
  a numpy logistic IRLS fitter and the chart-swap permutation.
- `national-charts/`:
  - 149 sourced national founding charts (122 countries) from legal founding
    moments, using history sources only
  - `CHART_RULE.txt`, the selection rule
  - `build_charts.py`
- `reports/Mundane astrology war signatures.md`: a literature review with a
  ranked list of testable claims.

## Ideas the user has floated for next projects

- Saturn–Neptune cycles and oil prices or production
- Uranus in Gemini and technology breakthroughs (patents as an objective measure)
- Conditional effects: astro factors only in already-stressed systems, tested
  out-of-sample against a proper social-science baseline
- ACLED replication of the one open war lead: the Mars–Pluto conjunction and GED
  event-count surges, an exploratory result with p = 0.006 that was never locked
