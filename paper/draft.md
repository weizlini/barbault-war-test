# Eleven Pre-registered Tests of Mundane-Astrology War Signatures Against Historical Conflict Data, 1400–2025

**[Author name]**

*Draft, 17 December 2026. Not for circulation. Items marked TODO are unfinished.*

---

## Abstract

Mundane astrology is the branch of astrology that forecasts collective events. It
has claimed for two thousand years that particular planetary configurations mark
the outbreak, location and ending of wars. These claims are rarely tested against
systematic data. We tested eleven of them, each specified in advance in a hypothesis
file committed to a public git repository. For the last six, git history shows the
file was published before any analysis code existed.

The claims span the modern Western, medieval Arabic–Latin and national-chart
traditions:

- Mars–Pluto hard aspects
- André Barbault's Cyclic Index
- Saturn–Pluto hard aspects (Tarnas)
- Guido Bonatti's rule that wars do not end while Mars is retrograde, in its daily
  form and as written for the Aries ingress chart
- Mars on the angles of the Aries ingress chart, mapped as astrocartography lines
- national-chart synastry, with the enemy's Ascendant in the 7th or 12th house
- transits to 149 national founding charts in an out-of-sample forecasting panel
- transits to the birth charts of national leaders, first explored on 1875–1969 and
  then tested on held-back data from 1970–2014

Outcomes come from six public datasets:

- Correlates of War (COW) interstate wars
- COW Militarized Interstate Disputes, 1816–2014
- UCDP Georeferenced Event Dataset, 1989–2025
- UCDP Conflict Termination
- the Caldara–Iacoviello Geopolitical Risk index, 1900–2026
- the Brecke Conflict Catalog, 900–2000

Null distributions preserve the structure of each outcome: its autocorrelation,
seasonality, geographic clustering, or a country's own conflict history and
neighbourhood. **None of the eleven primary hypotheses was supported. None reached
even an uncorrected p < 0.05; the smallest primary p was 0.19.**

Several exploratory findings looked impressive at first, with nominal p down to
0.0007. Each one failed on independent data, was confined to the period its theory
was built from, or reversed direction. An open scan of 422 transit combinations in
leaders' birth charts named one candidate; the held-back years showed it was chance
(0.90×). One exploratory lead has not yet been
replicated: the Mars–Pluto conjunction and daily conflict-event counts. We argue
that the pattern of early hits dissolving under replication is the main finding.
It is a concrete demonstration of how persuasive astrological case evidence arises
from small, in-sample, flexibly analysed data.

---

## 1. Introduction

Mundane astrology is the astrology of nations, rulers and collective events. It is
among the oldest branches of the discipline, and war is its central subject:

- **Medieval Arabic–Latin authors** read wars from yearly charts cast for the
  Sun's entry into Aries, and from conjunctions of Mars and Saturn. Their
  rulebooks were transmitted to Latin Europe by Guido Bonatti.
- **Modern Western astrologers** associate wars with the slow outer-planet
  cycles. Examples are André Barbault's Cyclic Index and Richard Tarnas's
  Saturn–Pluto "crisis" periods.
- **Practising mundane astrologers** today forecast conflict from national
  founding charts and the transits that "activate" them.

These claims are, in principle, empirical. They name planets, aspects, orbs and
time windows, and they predict that conflict will be more frequent, more intense or
more localised when the configurations occur. Yet the supporting evidence is almost
entirely case-based: lists of famous wars that began near a given alignment. Case
lists cannot distinguish a real association from coincidence. This is especially
true when orbs are wide, the configurations cover a large share of all time, and
the examples were chosen by people who already knew the history.

The statistical literature on astrology mostly concerns natal astrology and
personality (e.g. Carlson 1985; Dean & Kelly 2003), and the Gauquelin "Mars effect"
controversy. Systematic tests of mundane claims against conflict data are rare. A
literature search for this project found only two independent tests of mundane war
rules, neither peer-reviewed in a mainstream venue, and both were null
(TODO: cite the two tests from the research notes).

Large, public, well-curated conflict datasets now exist, from political science.
Together they cover six centuries at annual resolution and two centuries at daily
resolution, and recent decades at the level of individual geolocated events. These
datasets make it possible to test mundane claims directly, with nulls that respect
the structure of conflict data.

This paper reports eleven such tests. Each primary hypothesis, outcome, statistic,
null model and pass threshold was written into a hypothesis file before the test
was run. For the last six tests, the file was committed and pushed to a public
repository before any analysis code existed.

### 1.1 Contributions

1. **Eleven pre-registered tests** of the main war signatures of three astrological
   traditions, on six independent datasets spanning 900–2025.
2. **Structure-preserving nulls** for conflict data:
   - circular shifts for autocorrelated series
   - per-year longitude rotations for geographically clustered events
   - within-host label shuffles for dyadic data
   - chart swaps to isolate natal specificity
   - within-leader circular shifts for leaders' own charts
3. **A database of 149 national founding charts** for 122 countries. Each is timed
   from documented legal founding moments using history sources only, under a
   selection rule fixed before any chart was compared with conflict data.
4. **Day-level birth dates for 2,380 of 2,802 national leaders** (Archigos 4.1,
   1840–2015), cleaned against Wikidata, with every disagreement flagged.
5. **An exploration–holdout design.** For leaders' charts we first scanned openly,
   on 1875–1969 only, and locked the one lead before opening 1970–2014.
6. **A record of how apparent discoveries fail.** We report every nominally
   significant exploratory result and what happened when it was tested again.

---

## 2. Claims tested

We selected the claims from a literature review of four traditions (modern Western,
medieval Arabic–Latin, Indian and Chinese). Candidates were ranked by how prominent
they are in the literature and how testable they are against dated conflict data
(see `reports/Mundane astrology war signatures.md`). Table 1 lists the eleven locked
primary hypotheses in the order they were run.

**Table 1. The eleven primary hypotheses.**

| # | Claim | Tradition / source | Outcome data |
|---|---|---|---|
| 1 | Violence surges when Mars and Pluto are in hard aspect (±3°) | Modern Western (folk) | UCDP GED daily deaths, 1989–2025 |
| 2 | Interstate disputes begin when Mars and Pluto are in hard aspect (±3°) | Modern Western (folk) | COW MID dispute starts, 1816–2014 |
| 3 | Conflict is more frequent when Barbault's Cyclic Index is low | Gouchon; Barbault (1967) | Brecke conflict starts, 1400–1899 |
| 4 | Wars do not end while Mars is retrograde (daily reading) | Bonatti, after Abu Ma'shar | COW interstate war end dates, 1816–2007 |
| 5 | Endings cluster in the 30 days after Mars stations direct (replication of an exploratory lead) | Derived from test 4 | UCDP Conflict Termination, 1946–2023 |
| 6 | Conflict outbreaks increase during Saturn–Pluto hard aspects (±10°) | Tarnas (2006) | Brecke conflict starts, 1400–1899 |
| 7 | Conflict events concentrate near Mars's angular lines in the Aries ingress chart | Abu Ma'shar via Bonatti; Lewis (astrocartography) | UCDP GED event locations, 1989–2024 |
| 8 | A country's enemy has its Ascendant in the country's 7th or 12th house | Lilly (1647); mundane synastry | MID dyads × 149 national charts |
| 9 | Transits of Mars, Saturn and Pluto to a nation's own chart mark the months it enters disputes | Standard mundane practice | MID country-month panel, 1816–2014 |
| 10 | In years with Mars retrograde at the Aries ingress, wars do not end until Mars goes direct | Bonatti, *Liber Astronomiae* Tr. 8 | MID force-level dispute endings |
| 11 | A country is targeted when transiting Pluto is in hard aspect (±3°) to its leader's natal Sun (the one lead from an exploration of 1875–1969) | Mundane practice on rulers' charts | MID target entries, 1970–2014 |

Tests 1 and 2 were the project's starting point. In the literature review, Mars–Pluto
turned out to be the weakest-sourced of the candidates: no primary or well-documented
secondary source treats it as a war signature. We report it because it was tested
first, and because it produced the project's first apparent discovery (§6).

Test 11 is different in kind. Astrologers who forecast war from a leader's chart do
not agree on one signature, and the commentary we found names a different transit
for each war, after the fact. Rather than pick one, we scanned every combination on
older data and locked whatever stood out (§4.5).

---

## 3. Data

**Table 2. Outcome datasets.**

| Dataset | Version | Coverage | Unit | Used in |
|---|---|---|---|---|
| COW Inter-State War Data (Sarkees & Wayman 2010) | 4.0 | 1816–2007 | 95 wars, day-level start and end dates | exploratory; 4 |
| COW Militarized Interstate Disputes (Palmer et al. 2022) | 5.0 | 1816–2014 | 2,436 disputes; 5,883 participations | 2, 8, 9, 10, 11 |
| UCDP Georeferenced Event Dataset (Sundberg & Melander 2013) | 26.1 | 1989–2025 | 417,968 events with coordinates | 1, 7 |
| UCDP Conflict Termination (Kreutz 2010) | 4-2024 | 1946–2023 | conflict episodes with end dates | 5; secondary for 10 |
| Geopolitical Risk index (Caldara & Iacoviello 2022) | 2026 release | 1900–2026 monthly; 1985–2026 daily | newspaper-based index | exploratory |
| Brecke Conflict Catalog (Brecke 1999) | 18-variable release | 1400–2000 (Europe from 900) | 3,708 conflicts | 3, 6 |
| COW Direct Contiguity (Stinnett et al. 2002) | 3.2 | 1816–2016 | dyad-years | 8, 9 |
| COW State System, major powers | 2016 | 1816–2016 | major-power periods | 8, 9 |
| Archigos political leaders (Goemans et al. 2009) | 4.1 | 1840–2015 | 3,409 spells in office, 2,802 leaders | 11 |

**Ephemeris.** All planetary positions come from the Swiss Ephemeris (Astrodienst),
using its built-in Moshier ephemeris. Positions are geocentric and tropical,
computed daily at 12:00 UT unless stated otherwise. Ingress moments are found by
solving for the Sun's longitude to within 10⁻⁸ degrees. Retrograde means the
longitude speed is negative. House cusps are Placidus.

**National charts.** Tests 8 and 9 use a purpose-built database of national founding
charts. The selection rule (`national-charts/CHART_RULE.txt`) was fixed before any
chart was compared with conflict data:

- **The moment:** the documented legal moment at which a state or regime came into
  being, such as independence taking effect, a proclamation or an act entering into
  force. It is set at the capital or the place of signing.
- **The time:** an explicit hour from a history source (gazettes, parliamentary
  records, diplomatic records, contemporary newspapers, academic histories).
  Astrology sources were not used.
- **Start-of-day times:** where the legal instrument took effect from a date with no
  hour, 00:00 local time was used.
- **One exception:** the USA uses the Sibly chart (4 July 1776, 17:10 local mean
  time, Philadelphia), named in advance as the standard astrological chart.
- **Gaps:** regimes with no documented time were excluded rather than guessed.

Research agents compiled the times by region, with a second pass on the excluded
regimes involved in the most disputes. Of 270 candidate regime-rows, **149 are
usable, covering 122 countries**: 98 explicit times, 50 start-of-day times and the
Sibly chart. Rows with conflicting sources, approximate times, timed session
openings rather than votes, or uncertain historical time zones are flagged. They
are dropped in a pre-specified robustness check. Appendix A summarises the
database.

**Leaders' birth dates.** Archigos gives a full birth date for only 1,702 of its
2,802 leaders. The gaps include every US president from Grant to George W. Bush.
Spot checks also found errors, among them Hitler's birth recorded a month late. We
matched each leader to Wikidata in two ways:
- through the Wikipedia link Archigos supplies, where there is one;
- otherwise, against everyone Wikidata lists as holding a country's head-of-state or
  head-of-government office, requiring the same birth year, a shared surname and the
  same country.

Two matches were corrected by hand, with written reasons. Only day-precision
Wikidata dates are used. The final table has day-level dates for 2,380 leaders and
86% of leader spells, against 62% from Archigos alone. Where both sources give a
date they agree exactly for 87–93% of leaders. The disagreements are mostly
Archigos errors, all flagged (Appendix C). Birth times are almost never documented,
so leaders' charts are computed for 12:00 UT and have no houses or angles.

---

## 4. Methods

### 4.1 Pre-registration through git

Each test lives in its own folder with a `HYPOTHESIS.txt` that fixes:

- the source of the claim and exact operational definitions
- **one primary test**, with its outcome, statistic, null model and a directional
  pass rule (the predicted direction AND p below threshold)
- a secondary test, and a list of exploratory comparisons with their count
- base rates computed from the ephemeris alone, before any conflict data was used

Changes of plan after a test has run are recorded only in the test's
`observations.txt`. A change before any run is made by writing a new hypothesis file
that names and keeps the old one. This happened once: test 9 widened its house
features from the 7th house alone to all twelve houses.

The repository history is the audit trail. For tests 6–11, the hypothesis file was
committed and pushed in a commit that comes before the commit adding any analysis
script. For tests 1–5, the hypothesis files were written before the first run but
committed together with their results, so their order is asserted but not provable
from git (Table 3). Earlier exposure to the same data is disclosed in the hypothesis
files where relevant, for example test 10's overlap with test 4's samples.

**Table 3. Verifiable ordering.**

| # | Hypothesis commit | First script commit | Order provable from git |
|---|---|---|---|
| 1 | a1a5624 | a1a5624 | No (same commit) |
| 2 | 6d1851f | 6d1851f | No |
| 3 | 3fc8ebb | 3fc8ebb | No |
| 4–5 | 80b82a0 | 80b82a0 | No |
| 6 | 7cb0914 | 0df1e02 | Yes |
| 7 | 4915cd4 | 1a4a082 | Yes |
| 8 | 78bd1ab | 4dc66b3 | Yes |
| 9 | f966639 (v1); 43863b7 (v2) | f1ed90f | Yes |
| 10 | 8864e9f | 13f3b20 | Yes |
| 11 | ff0995b (exploration plan: 377630a) | cbd5ce9 (exploration script: 619b041) | Yes |

### 4.2 Multiple testing

The eleven primary tests are treated as one family. From test 6 onward, each new
hypothesis set its threshold by Bonferroni over all primaries locked so far
(0.05/6, 0.05/7, …, 0.05/11 = 0.0045). Since no primary p-value falls below 0.1,
Bonferroni and Holm give the same verdicts, and no correction changes any conclusion.
Each hypothesis file also states how many exploratory comparisons it plans, so the
reader can see how many nominal hits chance alone would produce.

### 4.3 Null models

Conflict data are autocorrelated, seasonal, geographically clustered and
dominated by repeated rivalries. Naive tests that treat days, events or disputes as
independent produce far too many false positives. Each test therefore uses a null
that preserves the relevant structure:

- **Circular shift (tests 1–4, 6, and the exploratory GPR tests).** The outcome
  series is shifted against the astrological mask by every possible offset,
  excluding short shifts: 30 days for daily data, 60 months for monthly data, 10
  years for annual data. The shift-sum statistic is computed exactly with FFT
  cross-correlation. This keeps the outcome's own autocorrelation and the mask's
  run structure intact.
- **Detrending (tests 3, 6).** Annual counts are transformed as log(1 + n) minus a
  51-year centered rolling mean. This removes the long-run recording trend in
  historical catalogues, which would otherwise line up with the slowest planetary
  cycles.
- **Per-year longitude rotation (test 7).** Each year's set of Mars lines is rotated
  by an independent uniform random longitude. This keeps the geography and
  clustering of that year's conflicts. The effective sample size is the number of
  years (36), not the number of events (374,765).
- **Within-host shuffle (test 8).** For each national chart as "host", the "fought"
  label is shuffled among that country's plausible opponents. These are contiguous
  states or pairs including a major power, plus every pair that actually fought.
  The shuffle keeps the number fought, the host's house sizes and its
  neighbourhood. With the hit count as statistic, the null is a sum of independent
  hypergeometric draws.
- **Chart swap (test 9).** Transit features computed for one chart are assigned to
  another country's rows by a random permutation of charts. Every chart shares the
  same sky in a given month, so this null cancels any sky-wide effect. It isolates
  the claim that a country's own chart carries information.
- **Window reassignment (test 10).** The 28 observed window lengths are placed at the
  Aries ingresses of randomly drawn other years. This keeps the season and the
  window lengths.
- **Within-leader circular shift (test 11 and its exploration).** Each leader's event
  days are shifted together by a random offset, between 30 days and their tenure
  minus 30 days, and wrapped within that leader's own days in office. This keeps
  each leader's number of events and their clustering. The comparison is with the
  same leader's other days, which controls for belligerent leaders and turbulent
  eras.

### 4.4 Test 9: the forecasting panel

Test 9 is the most direct test of how mundane astrologers actually forecast.

- **Rows:** one per country-month, 1816–2014, for every month in which a usable
  chart is in force: 97,096 country-months across 122 countries.
- **Outcome:** whether the country starts any MID participation that month.
- **Baseline model:** logistic regression on eight conflict-history and structural
  predictors, all lagged:
  - onsets in the previous 12 months, and in months 13–60
  - time since the last onset
  - ongoing disputes
  - major-power status
  - number of land neighbours
  - neighbours with recent onsets
  - worldwide onsets in the previous 12 months
- **Full model:** the baseline plus 51 transit features. Each is the fraction of
  days in the month on which:
  - transiting Mars, Saturn or Pluto is within 3° of a hard aspect to the natal
    Ascendant, MC, Sun, Moon or Mars (15 features), or
  - the planet occupies each of the 12 natal Placidus houses (36 features).
- **Fitting:** an L2 penalty of 1.0 on standardized features.
- **Split:** train on 1816–1969, test on 1970–2014.
- **Statistic:** the reduction in test-set mean log loss from adding the transits,
  D_own, compared with 1,000 chart-swap permutations.

### 4.5 Leaders' charts: exploration, then a locked holdout test

Before any leader's chart was compared with conflict data, a plan was committed that
split the MID record in two:
- **Exploration:** 1875–1969.
- **Holdout:** 1970–2014. Nothing about leaders' charts in this period was counted,
  plotted or summarised until a hypothesis had been locked.

**The exploration** looked at four kinds of entry into a dispute, by the country
whose leader's chart is read:
- initiators (originators on side A)
- all entries
- targets (originators on side B)
- entries reaching use of force

For each, it scanned 422 cells:
- 7 transiting bodies (Sun, Mars, Jupiter, Saturn, Uranus, Neptune, Pluto)
- against 10 natal points (the Sun to Pluto, including the Moon)
- for 5 aspects plus their hard-aspect union, with a 3° orb
- plus eclipses falling on the natal Sun or Mars

The null was the within-leader circular shift, with 2,000 permutations and
family-wise p-values from the minimum p in each permutation. It also compared
leaders born with "warlike" natal aspects against other leaders of the same country.

**The holdout test.** The plan named in advance what would count as a lead: a hard
aspect from a malefic planet, in the direction the tradition predicts, that stood
out or led a coherent group. The one candidate was locked as test 11 and run once
on 1970–2014, with 10,000 permutations and a one-sided p-value.

---

## 5. Results

**Table 4. Primary results.** Each is NOT SUPPORTED.

| # | Claim | Primary statistic | Expected under null | Ratio / effect | p |
|---|---|---|---|---|---|
| 1 | Mars–Pluto → GED daily death flare-ups | mean flare-up +0.042 on aspect days | +0.008 | small, positive | 0.19 |
| 2 | Mars–Pluto → MID dispute starts | 138 starts | 136.2 | 1.01× | 0.89 |
| 3 | Barbault index → Brecke starts, 1400–1899 | r = −0.025 | 0 | r² = 0.0006 | 0.54 |
| 4 | Mars retrograde → fewer COW war endings | 7 endings | 9.0 | 0.78× | 0.61 |
| 5 | Endings after Mars stations direct (UCDP) | 6 endings | 8.2 | 0.73× (wrong way) | 0.45 |
| 6 | Saturn–Pluto → Brecke starts, 1400–1899 | r = −0.023 | 0 | wrong sign | 0.60 |
| 7 | Mars ingress lines → GED event share | 23.89% | 22.33% | 1.07× | 0.58 |
| 8 | Enemy Ascendant in 7th/12th house | 166 hits | 168.5 | 0.99× | 0.77 |
| 9 | Own-chart transits improve forecasts | D_own = −6.2×10⁻⁴ | −8.8×10⁻⁴ | worse than baseline | 0.20 |
| 10 | No endings in Bonatti's ingress windows | 15 endings | 14.3 | 1.05× | 0.91 |
| 11 | Pluto hard to leader's natal Sun → country targeted (1970–2014) | 84 target entries | 93.2 | 0.90× | 0.87 |

TODO: Figure 1, a forest plot of observed/expected ratios with 95% intervals for all
eleven primaries.

### 5.1 Planetary aspects and conflict onset (tests 1, 2, 6)

**Test 1, Mars–Pluto and violence (GED).**

- **Sample:** 358,130 exactly dated events. The daily flare-up was defined as
  log(1 + deaths) minus a 61-day centered median. Mars–Pluto hard aspects within
  ±3° covered 963 days (7.1%).
- **Result:** flare-ups on aspect days averaged +0.042 against +0.008 expected
  (p = 0.19).
- **Secondary:** "explosion" days, the top 5% of flare-ups. There were 47 on
  aspect days against 48.2 expected (0.98×, p = 0.88).

**Test 2, Mars–Pluto and dispute starts (MID).**

- **Sample:** 2,073 disputes below war level with known start days, about 22 times
  the size of the COW war list that motivated the hypothesis.
- **Result:** 138 started on aspect days against 136.2 expected (1.01×, p = 0.89).
  None of about 25 comparisons reached p < 0.05.
- **No severity gradient:** threats 0.23×, displays 0.93×, uses of force 1.08×,
  war-level 0.83×.

**Test 6, Saturn–Pluto (Brecke, 1400–1899).**

- **Sample:** a ±10° orb covers 22.1% of days. Years mostly in orb had
  5.78 conflict starts per year; years never in orb had 5.88.
- **Result:** the correlation between the yearly share of days in orb and
  detrended starts was r = −0.023 (p = 0.60).
- **Secondary:** MID starts were 0.98× (p = 0.80).
- **Wide orbs:** Tarnas's ±15° does no better. That orb covers a third of all time,
  so any famous war has about a one-in-three chance of "matching" by chance.

### 5.2 Barbault's Cyclic Index (test 3)

- **Locked test:** on 2,905 conflicts in the Brecke catalogue for 1400–1899, the
  index explained essentially none of the variation in detrended conflict starts
  (r = −0.025, r² = 0.0006, p = 0.54). Active conflicts gave r = −0.062 (p = 0.35).
- **Europe, 900–1899:** the region with the best historical record shows
  r = +0.01 (p = 0.67).
- **Large wars only, 1400–1899** (TODO: confirm how many conflicts each subset
  contains): wars with at least 10,000 deaths gave r = −0.02, and wars with at
  least 100,000 deaths r = +0.05.

The index's only support comes from the twentieth century, as an exploratory
analysis of the Geopolitical Risk index showed:
- **1900–1959:** r = −0.67, p = 0.002, the period in which Barbault constructed
  and illustrated the index.
- **After 1960:** the correlation vanishes (r = +0.08), and coverage of acts of war
  moves the opposite way (r = +0.21, p = 0.01).

### 5.3 Bonatti's Mars-retrograde rule (tests 4, 5, 10)

Mars is retrograde on 9.4% of days. Wars and disputes end on retrograde days
slightly less often than chance, but never significantly:
- COW wars: 7 against 9.0 (0.78×, p = 0.61).
- MID use-of-force disputes: 85 against 103.1 (0.82×, p = 0.12).
- All MID disputes: 1.00× (p = 0.99).

The strict reading, that no war ends until Mars goes direct, is plainly false. Seven
of 95 COW wars ended during retrograde.

Bonatti actually states the rule for the yearly chart. It applies in years when Mars
is retrograde at the Aries ingress, from the ingress until the direct station
(test 10):
- **Windows:** 28 years in 1816–2023, 1,038 days in total (1.4%).
- **Result:** 15 MID use-of-force disputes ended inside these windows, against
  14.3 expected (1.05×, p = 0.91).
- **A clear counterexample:** the Crimean War dispute ended with the Treaty of
  Paris on 30 March 1856. That was ten days after an Aries ingress with Mars
  retrograde, and about six weeks before Mars stationed direct.

Test 5 was a replication of an exploratory lead, discussed in §6.

### 5.4 Astrocartography of the Aries ingress (test 7)

- **Sample:** 36 ingress years, 1989–2024, with 374,765 GED events located to
  first-order administrative regions or better.
- **Result:** the mean yearly share of events within 10° of longitude of a Mars
  angular line was 23.89%, against 22.33% under per-year rotation (1.07×,
  p = 0.58). The death-weighted share gave p = 0.57.
- **Exploratory:** none of 15 comparisons reached p < 0.05. These covered each
  angle, each violence type, other orbs, the other quarterly ingresses, new
  conflicts only, and Saturn lines as a control.
- **Why the sample is small:** a year's share swings from 1% to 75% depending on
  whether its lines cross that year's main war zone. The test therefore has 36
  effective observations. It rules out large effects of the kind astrocartography
  claims, but not small ones.
- **Geometry check:** the hour-angle geometry was checked against horizon
  coordinates. At the computed lines, Mars sat on the meridian and at 0° altitude.

### 5.5 National charts: synastry and transits (tests 8, 9)

**Test 8, the enemy in the 7th or 12th house.**

- **Sample:** 1,483 plausible chart pairs, of which 515 fought at least once.
- **Result:** the guest's Ascendant fell in the host's 7th or 12th house in 16.1%
  of fought pairs and 16.6% of non-fought pairs. That gives 166 hits against
  168.5 expected (0.99×, p = 0.77). The guest's Sun gave p = 0.51.
- **Robustness:**
  - explicit times only: 0.94×, p = 0.53
  - flagged charts dropped: 0.94×, p = 0.57
- **Exploratory:** the one nominally significant result was the guest's Mars in the
  host's 7th or 12th house. It occurred *less* often than expected (0.90×,
  p = 0.048), the opposite of the claim.
- **The largest rivalries:** India–Pakistan, China–Taiwan, Greece–Turkey and
  USA–China place each other in houses unrelated to enemies.

**Test 9, transits.**

- **Result:** adding own-chart transits made 1970–2014 forecasts slightly *worse*
  than the conflict-history baseline (D_own = −6.2×10⁻⁴). Transits to swapped
  charts made them worse still (null mean −8.8×10⁻⁴, sd 2.9×10⁻⁴, p = 0.20).
- **Coefficient signs:** 8 of the 15 aspect coefficients were positive, which is
  chance level. The claim predicts all 15.
- **Other versions:** the secondary outcome (use-of-force onsets) gave p = 0.19.
  The two robustness checks gave p = 0.62 and 0.32.
- **Exploratory:** none of 16 comparisons reached p < 0.05. These covered each
  planet, each natal point, other orbs, war-level onsets, the reverse time split,
  and Jupiter and Venus transits against dispute endings.
- **Houses:** with all twelve houses allowed, the largest weights went to Pluto in
  the 10th, Saturn in the 5th and Pluto in the 9th. The tradition's war houses (4th,
  7th, 12th) were not among them.

### 5.6 Leaders' charts (exploration and test 11)

**The exploration, 1875–1969.** The sample was 886 initiator entries across 323
leader spells, and 1,963 entries of all kinds across 529 spells.

- **Overall:** the scan looks like noise. The number of cells with p < 0.05 was 17,
  29, 28 and 19 for the four outcomes, against 21 expected by chance. Hard aspects of
  Mars, Saturn, Uranus and Pluto were above 1.0× in exactly half their cells.
- **Mars square the natal Sun**, the transit people most often expect: leaders did
  not start disputes under it. Initiators gave 22 against 29.2 expected (0.75×,
  p = 0.19), slightly the wrong way.
- **"Warlike" birth charts:** leaders born with Sun–Mars, Mars–Saturn or Mars–Pluto
  in hard aspect started or joined no more disputes per year than other leaders of
  the same country. Rate ratios were 0.74–1.18, every p > 0.22.
- **The most extreme cell was an era effect.** Neptune trine the natal Pluto, for
  targets, gave 78 against 54.0 (1.44×, p = 0.0005, family-wise p = 0.0005). Natal
  Pluto is nearly the same for everyone born in one decade, and Neptune moves about
  2° a year, so this cell simply marks leaders born around 1880–1890 who held office
  during the Second World War: Hitler, Mussolini, Stalin and the leaders of states
  overrun in 1939–1940. With WWII dates removed it falls to 1.19× (p = 0.23).
- **The one candidate** was Pluto in hard aspect to the natal Sun, for targets:
  74 against 56.1 (1.32×, p = 0.017), and 1.38× (p = 0.004) without WWII in a
  post-hoc check. It is a classic transit for a ruler challenged by force. The
  excess was spread over 38 leaders, and it led a coherent group: Saturn and Pluto
  hard to the natal Sun and Mars were all 1.11–1.35× for targets. But its
  family-wise p was 0.99.

**Test 11, 1970–2014.**

- **Result:** 84 target entries fell on days with Pluto in hard aspect to the
  leader's natal Sun, against 93.2 expected (0.90×, p = 0.87). The sample was 1,159
  events across 432 leader spells.
- **Secondary:** all entries gave 1.03× (p = 0.35).
- **Robustness:** a 2° orb gave 0.92×, and using only unflagged Wikidata birth
  dates gave 0.88×.
- **The supporting group vanished:** Saturn hard to the natal Sun and Mars gave
  0.99× and 1.03×.
- **What is ruled out:** a rough one-sided upper 95% bound on the ratio is 1.05×,
  which excludes the 1.3× the exploration suggested.
- **One nominal hit:** entries reaching use of force gave 1.25× (p = 0.020). It was
  one of seven exploratory comparisons, on a different outcome from the one locked,
  and it was not significant in the exploration (p = 0.11).

---

## 6. Apparent discoveries and what happened to them

The project produced several results that would have looked like strong evidence
had the investigation stopped early (Table 5). Each was either exploratory or
in-sample. Each one was then tested on independent data, outside its source period,
or with a larger or differently defined sample.

**Table 5. Nominally significant results and their fate.**

| Apparent discovery | Nominal p | Follow-up | Outcome |
|---|---|---|---|
| COW war starts near Mars–Pluto hard aspects: 14 vs 6.3 | ≈ 0.006 | MID (2,073 disputes), GED, GPR | 1.01×, 0.98×, 1.03×. Not replicated. MID's own war-level disputes, dated from the first incident: 0.83× |
| Barbault index vs GPR threats, 1900–2026: r = −0.42 | 0.0007 | Split at 1960; Brecke 1400–1899; Europe 900–1899 | Confined to 1900–1959 (the period that inspired the theory); null elsewhere |
| COW war endings in the 30 days after Mars stations direct: 9 vs 3.6 (14 vs 5.4 at 45 days) | 0.010 (0.0009) | Locked replication on UCDP termination | 6 vs 8.2, the wrong way. Partly driven by short wars starting and ending near the same station |
| Saturn–Pluto and COW war starts: 28 vs 21.0 | 0.04 | Brecke 1400–1899 (locked); MID | r = −0.02; 0.98×. The COW list includes WWI and WWII, the wars the claim was built on |
| Mars in an enemy's 7th or 12th house | 0.048 | — | The opposite direction to the claim |
| Neptune trine leaders' natal Pluto, targets, 1875–1969: 78 vs 54.0 | 0.0005 (family-wise 0.0005) | WWII dates removed | 1.19×, p = 0.23. An era marker: a generational natal point and a slow planet pick out leaders in office in WWII |
| Pluto hard to leaders' natal Sun, targets, 1875–1969: 74 vs 56.1 | 0.017 | Locked test on held-back 1970–2014 (test 11) | 84 vs 93.2 (0.90×), p = 0.87 |
| Mars–Pluto conjunction (±5°) and GED event-count explosions: 33 vs 17.0 | 0.006 | **Not yet replicated** | Event counts only (not deaths); one of about 50 comparisons; same direction in both halves of 1989–2025 |

Four regularities stand out:

1. **Small, famous samples.** Apparent effects concentrated in small lists of
   famous events, such as the 95 COW wars and the two World Wars. They vanished in
   samples ten to a hundred times larger covering the same period.
2. **In-sample periods.** Apparent effects appeared in the period the theory was
   built to explain and nowhere else. Barbault's index matches the World Wars era
   and nothing before or after.
3. **Flexible analysis.** Apparent effects depended on details that could have
   been chosen differently: the window length (the after-direct effect fails at 15
   days), the dating convention (COW start date versus first militarized incident)
   or the outcome measure (event counts but not deaths).
4. **Many looks.** An open scan of 422 cells for each of four outcomes produced the
   project's smallest p-value. The best-looking cells were either eras in disguise
   or failed on held-back years. About 5% of cells clear p < 0.05 by chance, and a
   scan this size always offers some cells an astrologer could read meaning into.

These are the conditions under which astrological case evidence is normally
produced. The results suggest that case evidence for these claims is what one would
expect from coincidence plus selection.

---

## 7. Discussion

### 7.1 What the results do and do not show

Across eleven pre-registered hypotheses, the operationalisations tested here show no
association with the starting, intensity, location, ending or pairing of wars:
outer-planet aspects, a composite cycle index, retrograde rules, ingress-chart
angularity, national synastry, national transits and transits to leaders' birth
charts. The finding is narrower
than "astrology does not work":

- **The tests are proxies.** Every test is a computational version of a
  traditional claim. The daily retrograde rule simplifies Bonatti, and test 10
  restores his ingress condition. The astrocartography test uses one global ingress
  chart rather than charts cast for each capital. The national-chart tests depend
  on one defensible but contestable choice of chart for each nation. The leader
  tests have no birth times, so no houses, angles or Ascendant transits, and use one
  leader per country even where astrologers might read another. A negative
  result for a proxy does not refute every reading of a tradition. Still, the
  proxies were chosen to be the most direct and most favourable versions we could
  specify in advance. Test 9 in particular gave transits every chance: 51 features
  and every house.
- **Power differs between tests.** Some tests have high power against modest
  effects: test 2, with 2,073 disputes, and test 9, with 97,096 country-months.
  Others have low power: test 7 has 36 effective years, test 10 about 14 expected
  endings, and test 11 about 93 expected entries (though its upper bound, 1.05×,
  still excludes the effect the exploration suggested). TODO: report for each primary the largest effect the data
  exclude (equivalence bounds, or 95% intervals on the ratio). That would state
  what is ruled out, not only what is not detected.
- **The tests are not independent.** Several reuse the same conflict histories
  (MID appears in tests 2, 8, 9, 10 and 11), and some planetary configurations are
  correlated. Eleven null results are therefore less than eleven independent pieces
  of evidence. MID dispute starts had also been used before the leader exploration;
  what was held back for test 11 was any comparison of leaders' charts with
  post-1969 conflict.

### 7.2 Mechanism

A common objection to statistical tests of astrology is that no physical mechanism
could link planetary positions to human conflict: the gravitational pull of a
person in the same room exceeds that of Mars. We did not assume a mechanism. Many
astrologers describe the link as symbolic or synchronistic rather than causal.
Such a link cannot be tested through its mechanism, but it can be tested through
its correlations. In science a robust correlation often comes first and forces the
search for a mechanism: tides were tied to the Moon long before gravity explained
them. A correlation is the minimum such a claim must deliver. Absent one, the
question of mechanism does not arise.

### 7.3 Data quality and measurement

- **The datasets measure different things.** Conflict datasets record different
  constructs: a war's official start, a first militarized incident, newspaper
  attention, a geolocated event. Their dating conventions differ by weeks to
  months. We used several datasets for each claim to show that the null results do
  not depend on one source's conventions.
- **Historical catalogues** (Brecke) are incomplete and weighted toward Europe and
  East Asia. We detrended for recording intensity.
- **National-chart times** carry real uncertainty. This is why charts with
  conflicting sources or approximate times are flagged and dropped in robustness
  checks. Neither the explicit-time-only nor the unflagged versions changed any
  result.
- **Leaders' birth dates** in Archigos contain errors as well as gaps. Examples are a
  month's error for Hitler, day and month swapped (Lloyd George, Habyarimana),
  unconverted lunar-calendar dates for Japanese prime ministers, and wrong years
  (King Salman). Wikidata was preferred where it gives a day-precision date for the
  matched person, and every disagreement is flagged. Restricting test 11 to
  unflagged Wikidata dates did not change the result.

### 7.4 AI-assisted research

This project was carried out with an AI coding assistant. It located and downloaded
the datasets, wrote the analysis code, ran research agents to compile the
national-chart database, matched leaders to Wikidata, and drafted the observation
reports. That made it possible to run eleven tests, an open exploration and several
replications in days rather than months.

That speed is a hazard as well as an advantage. The faster tests can be run, the
more of them get run, and the more likely a nominal hit becomes. Locking each
hypothesis in a public repository before analysis is what made the speed safe. We
suggest this pairing of fast, AI-assisted analysis with git-based pre-registration
as a general template for exploratory empirical work.

A human should still check the AI's work. The national-chart times were compiled
from web sources by automated research agents, and a manual audit of a sample of
rows is warranted before the database is reused (TODO). The same holds for the
leader birth-date matches made by name.

### 7.5 Remaining questions

- **The open lead.** One exploratory lead remains: a possible excess of daily
  conflict-event counts near Mars–Pluto conjunctions. It should be locked and
  tested on ACLED, which codes events independently of UCDP.
- **Untested traditional signatures.** These include Mars–Saturn conjunctions,
  eclipse visibility zones and Ptolemaic chorography.
- **Leaders' charts with birth times.** For the minority of leaders with a documented
  birth time, transits to the angles and houses could be tested. That sample would
  be small and skewed toward recent leaders of large states.
- **Conditional effects.** A fuller test would ask whether astrological variables
  add predictive information to a serious social-science conflict-forecasting model
  (for example, one including regime type, economic shocks and drought), judged on
  unseen data. Test 9 is a first step in that direction with a minimal baseline.

---

## 8. Conclusion

We tested eleven mundane-astrology claims about war from three traditions, including
the charts of nations and of their leaders. We used six conflict datasets spanning
eleven centuries, each hypothesis was locked before analysis, and every null
preserved the structure of the data. None was supported.
The apparent successes that motivate such claims arose in small, famous or
in-sample sets of wars. They disappeared in larger, independent or out-of-sample
data. When we let the data choose the signature, with an open scan of leaders'
charts, the one candidate it chose failed on the years we had held back.

---

## Data and code availability

All code, hypothesis files, outputs, the national-chart database and the leader
birth-date table are at
github.com/weizlini/barbault-war-test (TODO: archive a tagged release on Zenodo
with a DOI). The conflict datasets are public and are cited below.

TODO: check the redistribution terms for Brecke and COW before including raw
copies in the archive.

---

## References

TODO: verify every reference against the original before submission.

- Barbault, A. (1967). *Les astres et l'histoire*. Paris: J.-J. Pauvert.
- Bonatti, G. (2007). *The Book of Astronomy* (B. N. Dykes, Trans.). Golden Valley, MN: Cazimi Press.
- Brecke, P. (1999). Violent conflicts 1400 A.D. to the present in different regions of the world. Paper presented at the 1999 Meeting of the Peace Science Society (International).
- Caldara, D., & Iacoviello, M. (2022). Measuring geopolitical risk. *American Economic Review*, 112(4), 1194–1225.
- Campion, N. (2004). *The Book of World Horoscopes* (rev. ed.). Bristol: Cinnabar Books.
- Baigent, M., Campion, N., & Harvey, C. (1984). *Mundane Astrology*. Wellingborough: Aquarian Press.
- Carlson, S. (1985). A double-blind test of astrology. *Nature*, 318, 419–425.
- Goemans, H. E., Gleditsch, K. S., & Chiozza, G. (2009). Introducing Archigos: A dataset of political leaders. *Journal of Peace Research*, 46(2), 269–283.
- Dean, G., & Kelly, I. W. (2003). Is astrology relevant to consciousness and psi? *Journal of Consciousness Studies*, 10(6–7), 175–198.
- Kreutz, J. (2010). How and when armed conflicts end: Introducing the UCDP Conflict Termination dataset. *Journal of Peace Research*, 47(2), 243–250.
- Lewis, J. (1978). *Astro\*Carto\*Graphy*. (TODO: full citation.)
- Lilly, W. (1647). *Christian Astrology*. London.
- Palmer, G., McManus, R. W., D'Orazio, V., Kenwick, M. R., Karstens, M., Bloch, C., Dietrich, N., Kahn, K., Ritter, K., & Soules, M. J. (2022). The MID5 dataset, 2011–2014: Procedures, coding rules, and description. *Conflict Management and Peace Science*, 39(4), 470–482.
- Ptolemy, C. *Tetrabiblos* (F. E. Robbins, Trans., 1940). Loeb Classical Library.
- Sarkees, M. R., & Wayman, F. W. (2010). *Resort to War: 1816–2007*. Washington, DC: CQ Press.
- Stinnett, D. M., Tir, J., Schafer, P., Diehl, P. F., & Gochman, C. (2002). The Correlates of War Project direct contiguity data, version 3. *Conflict Management and Peace Science*, 19(2), 58–66.
- Sundberg, R., & Melander, E. (2013). Introducing the UCDP Georeferenced Event Dataset. *Journal of Peace Research*, 50(4), 523–532.
- Tarnas, R. (2006). *Cosmos and Psyche: Intimations of a New World View*. New York: Viking.
- Vrandečić, D., & Krötzsch, M. (2014). Wikidata: A free collaborative knowledgebase. *Communications of the ACM*, 57(10), 78–85.
- Astrodienst. *Swiss Ephemeris* (pyswisseph binding). https://www.astro.com/swisseph/

---

## Appendix A. The national-chart database

- **Coverage:** 149 usable charts (122 countries) out of 270 candidate regime-rows,
  compiled in two passes.
- **Time basis:** 98 explicit, 50 start-of-day, and 1 astrological standard (the
  Sibly chart).
- **Dispute coverage:** both sides have a chart in force for 1,639 of the 3,871 MID
  initiator–target pairs (635 with explicit times only).
- **Main gaps:**
  - states with no founding act (the Ottoman Empire, Ethiopia, Qajar Iran, Sweden,
    Denmark, Qing China)
  - founding acts with no recorded hour (the USSR, Imperial Russia, Meiji Japan,
    Egypt, Syria and most of Latin America)
- **Sanity check:** computed charts reproduce published ones. The Sibly USA chart
  gives an Ascendant of 12°21′ Sagittarius. India, 15 August 1947 at 00:00 IST in
  Delhi, gives 0°51′ Gemini tropical, which is the familiar Taurus 7–8° in the
  sidereal zodiac.
- **Files:** the selection rule, the regional research files with sources for every
  time, and the build script are in `national-charts/`.

TODO: Appendix B, the exploratory comparisons for each test, from each
`results_summary.csv`.

## Appendix C. Leader birth dates

- **Coverage:** day-level birth dates for 2,380 of 2,802 Archigos leaders: 2,040 from
  Wikidata, and 340 from Archigos where Wikidata had no exact date. That is 86% of
  leader spells, 78–88% in every period since 1840.
- **How leaders were matched:**
  - 1,031 through Archigos's Wikipedia links
  - 1,141 against Wikidata head-of-state and head-of-government office holders
  - 2 by hand: Haile Selassie, first matched to his cousin, and Stalin, whose
    church-record birth year (1878) differs from the official 1879
  - 628 unmatched
- **Checks:**
  - Where both sources give a date, they agree exactly for 93% of link matches and
    87% of office-holder matches.
  - A random sample of 25 office-holder matches with no Archigos date to compare
    against all looked correct.
  - Atatürk has no date, because his exact birthday is unknown.
- **Flags:** 134 Archigos/Wikidata disagreements, 96 leaders with several Wikidata
  dates, and 79 office-holder matches made without a country check.
- **Files:** `leader-charts/`, with the build script, overrides and final table.
