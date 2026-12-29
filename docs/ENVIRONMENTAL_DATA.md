# Environmental covariates: where mosquito pressure comes from

*Written 23 December 2026. Every access fact below was established by issuing the
request, not from memory; the exact probe is given so it can be repeated.*

## Why this document exists

`docs/EPIDEMIOLOGY_JOIN.md` sets the question the framework answers: **"will this drug
work here, now?"** The epidemiological side of that is currently one table — WHO GHO
malaria incidence, by country and **year** (`src/dse/ingest/who_gho.py`).

For malaria, incidence is downstream of transmission, and transmission is downstream of
the mosquito. *Anopheles* abundance is driven by standing water for larvae and by
temperature and humidity for adult survival and for the development of the parasite
*inside* the mosquito. None of that is in the engine today.

The reason this is not merely more data plumbing is the lookback-window experiment the
framework is designed to run. The framework tests which lookback window best explains
treatment outcome — one month, one year, five years, ten. **That choice is evidence, not
a hyperparameter**: a signal that peaks at one month is mosquito breeding driven by
rainfall and temperature; a signal that only appears at ten years is resistance evolving
under drug pressure. A yearly-only covariate set cannot represent the short-window arm
of that comparison at all, so half the experiment is unrunnable until monthly
environmental covariates exist.

## Variables needed, and why each one

| Variable | Why it matters for mosquito pressure |
|---|---|
| Rainfall | Creates and refills larval habitat. Also destroys it: heavy rain flushes breeding sites. |
| Mean temperature | Sets larval development rate and adult survival. |
| **Diurnal temperature range** | Parasite development inside the mosquito (the extrinsic incubation period) is temperature-dependent and *non-linear*, so the daily swing changes transmission even when the mean does not. A mean alone is not a substitute. |
| Humidity | Adult mosquito survival; dry air shortens lifespan below the incubation period. |
| Surface / standing water | Where larvae actually are. The variable closest to the mechanism, and the hardest to obtain. |

## The access test every candidate had to pass

This project cannot create accounts, cannot fill in registration forms, cannot submit
personal details, and cannot accept terms on the project owner's behalf. A source that
requires any of those is **disqualified for automated use**, however good the science,
and is recorded as such with a note on what the project owner would have to do
personally.

## Candidates

### Verified by probe on 23 December 2026

| Source | Spatial | Temporal | Years | Account needed? | Verdict |
|---|---|---|---|---|---|
| **NASA POWER** (daily & monthly point API) | 0.5° lat x 0.625° lon (MERRA-2 native) | daily and monthly | 1981– | **No** | **Recommended** |
| Open-Meteo ERA5 archive API | ~9–31 km (ERA5-Land / ERA5) | hourly and daily | 1940– | **No** | Runner-up |
| Copernicus CDS (ERA5, ERA5-Land) | 9–31 km | hourly, monthly means | 1940– | **Yes** | **Disqualified** |
| MODIS LST / vegetation (LP DAAC) | 1 km | 8-day, monthly | 2000– | **Yes** (Earthdata Login) | **Disqualified** |
| CHIRPS v3.0 monthly | 0.05° (~5 km) | monthly | 1981– | No | Rejected on scope + stack |
| TerraClimate | ~4 km (1/30°) | monthly | 1958–2025 | No | Rejected on stack |
| WorldClim historical monthly | 2.5′, 5′, 10′ | monthly | 1950–2024 | No | Rejected on stack |
| JRC Global Surface Water | 30 m | monthly/yearly history | 1984–2024 | No | Rejected on stack + coverage |
| Malaria Atlas Project (GeoServer WFS/WMS) | varies | annual | varies | **No** | No climate variables; useful for boundaries |

### The evidence, source by source

**NASA POWER — recommended.** Probed with a plain unauthenticated request:

```
GET https://power.larc.nasa.gov/api/temporal/monthly/point
    ?parameters=PRECTOTCORR,T2M,T2M_MAX,T2M_MIN,RH2M
    &community=AG&longitude=74.35&latitude=31.52&start=2020&end=2021&format=JSON
→ HTTP 200, 2704 bytes, all five parameters returned
```

No key, no account, no registration, no form. The daily endpoint returns the same five
parameters plus `GWETTOP` (surface soil wetness, dimensionless 0–1) and accepts a
multi-year range in a single call (probed: `20190101`–`20201231` returned 731 days).
POWER's own methodology page states the meteorological grid: *"½° latitude by ⅝°
longitude grid from GMAO MERRA-2"*. Monthly meteorology runs *"Jan. 1, 1981 – as of the
previous year"*. Documented limits: 20 parameters per point request; regional requests
limited to one parameter; HTTP 429 exists but no numeric rate limit is published.

**Honest note on the licence.** POWER's home page, its monthly API page and its docs
landing page carry **no licence text** — checked 23 December 2026. The pages link to a
generic NASA disclaimer and give a project contact address. NASA Earth science data are
conventionally open, but this project should not assert a specific licence it could not
find in writing. Record the source as *NASA/POWER, no licence statement located; cite
the project* and let the report say exactly that. The attempt to read NASA's formal data
use policy at `earthdata.nasa.gov/.../data-use-policy` returned **HTTP 403**, so it could
not be quoted either.

**Open-Meteo ERA5 archive — runner-up, and why it lost.** Also verified open:

```
GET https://archive-api.open-meteo.com/v1/archive?latitude=31.52&longitude=74.35
    &start_date=1940-01-01&end_date=1940-01-02&daily=temperature_2m_mean
→ HTTP 200, data returned for 1940
```

It is **finer-grained than POWER** (ERA5-Land ~9 km against POWER's ~50 km) and reaches
back to 1940. It lost on three counts, all from its own terms page:

1. The free tier is **non-commercial only** — *"You may only use the free API services
   for non-commercial purposes"* — under **CC-BY 4.0**. Academic research at a public
   institution qualifies, so this is usable today, but it writes a licence restriction
   into the framework's foundation that POWER does not.
2. Hard rate limits: *"Less than 10'000 API calls per day, 5'000 per hour and 600 per
   minute"*, applied by IP, with *"the right to block applications and IP addresses"*.
3. It is a third-party re-host of ECMWF data rather than the publishing agency. For a
   dissertation the provenance chain matters.

It remains the obvious **upgrade path** if the ~50 km POWER grid proves too coarse: same
request shape, same point-based access, four times finer, no account. The ingester's
fetch layer is deliberately separable so this swap is a new fetch function, not a
rewrite.

**Copernicus CDS (ERA5 / ERA5-Land) — disqualified, verified.** The scientifically
ideal source, and the one the literature uses. Probed:

```
POST https://cds.climate.copernicus.eu/api/retrieve/v1/processes/
     reanalysis-era5-land-monthly-means/execute
→ HTTP 401 {"type":"permission denied","detail":"authentication required"}
```

Listing the available processes is open; **retrieving any data is not**. ERA5 therefore
cannot be fetched by this project automatically. *What the project owner would have to
do personally:* register an ECMWF account at `cds.climate.copernicus.eu`, accept the
ERA5 licence terms in their own name, generate a personal API token, and place it in a
local credentials file that is never committed. Only they can do this; it involves their
personal details and accepting terms, so it is out of scope for automated work. Note that
Open-Meteo already delivers ERA5-derived fields without any of that, which is why the
runner-up is attractive.

**MODIS land-surface temperature — disqualified.** NASA's LP DAAC distribution requires
Earthdata Login. `urs.earthdata.nasa.gov` is a sign-in page; data hosts behind it redirect
to it. *What the project owner would have to do personally:* create an Earthdata Login
account and authorise the LP DAAC application. Not attempted.

**CHIRPS v3.0 — open, but rejected.** Confirmed reachable without any account:

```
https://data.chc.ucsb.edu/products/CHIRPS/v3.0/monthly/global/tifs/
→ HTTP 200, directory of chirps-v3.0.YYYY.MM.tif from 1981
HEAD of chirps-v3.0.2020.01.tif → HTTP 206, content-length 21,719,760 bytes
```

Rejected for two reasons, neither of them access. First, it is **rainfall only** — it
answers one of five variables. Second, consuming it means downloading ~21 MB GeoTIFFs per
month and reducing them against country polygons, which needs a raster/GIS stack
(`rasterio`/GDAL) this project does not have and admin boundaries it does not yet carry.
The UCSB host also returned **HTTP 429** to repeated automated directory requests, so
bulk automated use would need careful throttling. CHIRPS is the right source if rainfall
later needs to be resolved below ~50 km; it is the wrong first source.

**TerraClimate — open, but rejected on stack.** ~4 km monthly, 1958–2025, and it
publishes exactly the right variable list (tmax, tmin, vapour pressure, precipitation,
soil moisture, runoff). Its THREDDS server answered without authentication
(`thredds.northwestknowledge.net:8080` → HTTP 200). Rejected because consumption means
netCDF/OPeNDAP subsetting plus polygon reduction — the same new heavy dependencies as
CHIRPS. Its own page carries no licence statement. **This is the best candidate for the
second iteration**, because its soil-moisture and runoff layers address the water
variable that POWER only proxies.

**WorldClim — open, rejected.** Genuine monthly series (not a climatology) for 1950–2024,
but delivered as 10-year zip archives of 120 GeoTIFFs each, downscaled from CRU-TS. Same
raster-stack objection; also no licence statement on the page. Only tmin, tmax and
precipitation — no humidity, no water.

**JRC Global Surface Water — open, rejected.** The clearest licence of any candidate:
*"produced under the Copernicus Programme and is provided free of charge, without
restriction of use."* Rejected because the monthly water-history product in the current
1984–2024 release covers only **2022–2024**, earlier years must be merged from previous
assets, the tiles are 30 m and encoded (*"files are encoded and must be decoded before
they can be mapped"*), and reducing 10°x10° 30 m tiles to a country-month value is a
GIS project in itself. This is the source to return to when surface water is tackled
properly.

**Malaria Atlas Project — open, but not a climate source.** Its GeoServer answered
unauthenticated (`data.malariaatlas.org/geoserver/ows?...GetCapabilities` → HTTP 200,
176 KB of WFS capabilities). The published layers are parasite-rate rasters, *Anopheles*
occurrence points (`Explorer:Anopheline_Data`) and **administrative boundaries**
(`Explorer:mapadmin_0_2022` and finer levels). No climate or surface-water covariates,
and the parasite-rate products are annual. Its real value to this task is the boundary
layers: that open WFS is the route to the admin-0 polygons the aggregation step will
eventually need.

## Recommendation

**Use the NASA POWER *daily* point API and aggregate to months inside the ingester.**

Not the monthly endpoint, and this distinction is the main technical finding of the
research. POWER's monthly `T2M_MAX` and `T2M_MIN` are the **monthly extremes**, not the
mean daily maximum and minimum. The probe shows it: for Lahore in May 2020 the monthly
`T2M_MAX` is 46.8 °C and `T2M_MIN` is 20.34 °C, a spread of 26.5 °C, and the "month 13"
annual field repeats 46.8 — i.e. the same figure is the extreme of the whole year.
Subtracting those two gives the monthly temperature *extreme* range, which is **not the
diurnal temperature range** the transmission models need and would be wrong by roughly a
factor of two.

The diurnal range has to be built as the mean over the month of each day's
(`T2M_MAX` − `T2M_MIN`). That requires the daily endpoint. Since the daily endpoint
accepts a multi-year range in one request and also carries `GWETTOP`, it is both the
correct and the cheaper route.

**Why POWER wins overall:** it is the only candidate that delivers all four atmospheric
variables plus a water proxy, by point, by month, with no account, no form, no licence
restriction, no GIS dependency, and no new heavy packages — the request is `requests` and
the response is JSON. Open-Meteo is finer and is the first upgrade; ERA5 proper is the
scientific ideal and is locked behind a login.

**The trap POWER sets, and that the ingester must defuse.** At the edge of the record
POWER returns `-999.0` fill values *inside an HTTP 200 response*:

```
GET .../daily/point?parameters=T2M&...&start=20261201&end=20261231
→ HTTP 200, "20261219":13.7, "20261220":-999.0, "20261221":-999.0, ...
```

An ingester that averaged that month would publish about −400 °C, or worse, a value that
looked merely odd rather than impossible. `-999.0` is converted to missing before any
arithmetic, and a month assembled from an incomplete set of days is reported as
incomplete rather than averaged over what happens to be present. Note also that recent
daily data is sourced from `GEOSIT` (GEOS-IT near-real-time), not MERRA-2 — the header
says so per request, and the ingester records it.

## What could NOT be sourced openly

Stating these plainly, because an honest gap is more useful than a source that quietly
needs a login.

1. **Surface and standing water extent, by region and month.** There is no open product
   that gives this at region-month resolution without a GIS pipeline. POWER's `GWETTOP`
   (surface soil wetness, 0–1, MERRA-2) is a **proxy, not a measurement of water bodies**
   — it describes how saturated the top soil layer is, not whether there is a pond. It is
   ingested, and it is labelled as what it is. JRC Global Surface Water is the real
   answer and is openly licensed, but its monthly history in the current release reaches
   back only to 2022 and arrives as encoded 30 m tiles.

2. **Larval habitat as such** — irrigation channels, borrow pits, rice paddy flooding,
   urban container breeding. No open global gridded product was found. This is a genuine
   limitation of any purely climatic mosquito-pressure proxy and should be stated in the
   report rather than papered over.

3. **ERA5 itself**, the source the literature standardises on, is unreachable without a
   personal account (verified 401 above). What is ingested is MERRA-2 via POWER, a
   different reanalysis. Any comparison with published ERA5-based work has to say so.

4. **A region-code to geography mapping.** POWER is a *point* API; `who_gho.py` keys on
   ISO3-style `region_code`. Nothing in this repository maps one to the other, and this
   document will not invent coordinates. The ingester therefore **requires the caller to
   supply the sampling points per region** and refuses unknown region codes, rather than
   shipping a geography table assembled from memory. Building that table is the next
   task, and the Malaria Atlas Project's open admin-0 WFS layer is the verified route to
   the polygons.

## How the region key works, and what the aggregation loses

`region_code` is kept identical to `who_gho.py` — ISO3 country codes, WHO region codes,
`GLOBAL` — so the two tables join on `(region_code, year)`; the environment table adds
`month`, which is strictly finer, so a yearly join is a group-and-reduce over months and
never a silent broadcast.

POWER's native key is a 0.5° x 0.625° grid cell. It maps up to `region_code` by an
**unweighted arithmetic mean over the sample points the caller supplies for that
region**, after each point's own daily values have been averaged to a month.

**What that loses, stated plainly because the code should not let a later reader assume
otherwise:** a country mean over a country that spans a desert and a river delta is close
to meaningless for mosquito breeding. The delta breeds mosquitoes year round; the desert
breeds none; the mean describes neither, and mosquito pressure is not linear in rainfall,
so averaging the input is not the same as averaging the pressure. The mean is also
unweighted by population and unweighted by area, so a country sampled at four points
weights each quarter equally no matter how many people or how much land each represents.
Sub-national regions, or population-weighted sampling, are the fix; until then the
aggregation is a documented approximation and the frame carries `grid_points` so a
consumer can see how thin the sampling was.

---

# Appendix, 29 December 2026: the region-code to sampling-geography mapping

*Item 4 of "What could NOT be sourced openly" said the mapping was the next task and that
the Malaria Atlas Project's open admin-0 WFS layer was the verified route. This appendix
records what was re-probed, what was measured and what was decided. Every number below was
produced by a command in this repository on this date; each one names its command.*

## The source still answers, and now carries both region-code vocabularies

Re-probed, unauthenticated, no account, no form, no terms accepted:

```
GET https://data.malariaatlas.org/geoserver/ows
    ?service=WFS&version=2.0.0&request=GetCapabilities
→ HTTP 200, 279 469 bytes  (was 176 KB on 23 December 2026; the document has grown)

GET .../ows?service=WFS&version=2.0.0&request=DescribeFeatureType
    &typeName=Explorer:mapadmin_0_2022
→ HTTP 200, 1 820 bytes
```

`Explorer:mapadmin_0_2022` still exists, alongside `_2013`, `_2018`, `_2021` and
generalised `_mg_5k` variants, and admin levels 1 to 3. Its feature type declares
`gid, iso, admn_level, name_0, id_0, code_0, type_0, source, geom, iso2`.

**`iso` and `iso2` together are the finding that matters.** The layer publishes each
country's ISO 3166-1 alpha-3 *and* alpha-2 code on the same feature, from the same polygon.
That settles a conflict this document had not noticed:

- `who_gho.py` keys on GHO's `SpatialDim`, which is **alpha-3** — `NGA`, `UGA`, `PAK`, as
  `tests/boundary/test_decision_layer.py` and `test_layer_separation.py` both show.
- The Layer 3 back-test keys on the WHO Malaria Threats Map download, which is **alpha-2** —
  `NG`, `UG`, `PK`. `docs/WHO_THREATS_MAP.md` §7 already flagged this, and flagged that the
  download's `ISO2` is not always ISO 3166-1 (`TA` and `TZ` both appear for Tanzania).

So "`region_code` is ISO3", which this document and `environment.py`'s docstring both say,
is **half the truth**. The mapping is therefore published under both codes, from one
fetched polygon per country, so the two keys cannot disagree about where a country is.
Nothing rewrites a region code anywhere.

Also fetched and recorded: the per-country `source` attribute. MAP's boundaries are not one
product — among the 52 countries in scope they come from GAUL 2015, GADM v2.8 and v3.6,
geoBoundaries, WHO regional offices, and national bureaus including Tanzania NBS 2020,
Uganda Bureau of Statistics 2020, Sierra Leone DSTI 2020 and the Royal Thai Survey
Department 2019. Each region carries its own, because a boundary from a national statistics
office and one interpolated out of GADM v2.8 are not the same evidence. MAP's capabilities
document carries **no licence text**, so the mapping records exactly that rather than
asserting one — the same discipline this document applied to POWER.

## Which regions actually need coverage: 52, measured not listed

Run against the committed WHO downloads by the back-test's own assembly:

```
python -I scripts/analysis/build_region_geography.py --points-per-region 8
→ Artemether-lumefantrine: 400 arms, 28 694 patients, 49 regions
  Artesunate-amodiaquine:  167 arms, 13 410 patients, 30 regions
  union: 52 region codes
```

The 49 and the 30 reproduce `BACKTEST_DESIGN.md` §8.1 exactly. The **union is 52**, not 49:
three countries appear only in the artesunate-amodiaquine arms. The codes are

```
AF AO BD BF BI BJ BR CD CF CG CI CM CO ER ET GA GH GM GN GQ ID IN KE KH KM LA LR MG ML MM
MW MZ NE NG PG PH PK RW SB SD SL SN SO SS ST TD TG TH TZ UG YE ZM
```

For context, the efficacy download names 71 region codes in total and the marker download
75; the 52 are those that survive the join. The mapping covers the 52 and no others, and a
test asserts that set rather than re-deriving it, so the list changing is something a reader
is told about.

## A country centroid is the wrong primitive, and this is how often it bites

The research document asserted that a single centroid for Nigeria is close to useless. Two
separate things turned out to be true, and both were measured rather than argued.

**First: the centroid is not even inside the country.** The area centroid of each of the 52
admin-0 polygons was computed and tested for containment against its own polygon:

```
python -I scripts/analysis/build_region_geography.py --points-per-region 8
→ area centroid falls OUTSIDE its own country for 6 of 52:
  COM, IDN, PHL, SLB, SOM, STP
```

Five are archipelagos whose centre of area is open sea; Somalia is a crescent whose centroid
sits in Ethiopia. **11.5% of the countries in scope.** A centroid-based mapping would have
sent POWER to the Indian Ocean for Somalia, got a well-formed year of marine weather back
inside an HTTP 200, passed `EnvironmentSchema`, and fitted Layer 3 on it. There is nothing
about a wrong coordinate that looks wrong.

**Second: one point does not describe a country even when it is inside it.** See below.

## The primitive used instead

The centre of a **POWER grid cell that the country's own polygon contains**. POWER resolves
any request to its own 0.5° × 0.625° MERRA-2 cell — about 55 km × 60 km in the tropics — so
a coordinate quoted finer than that is precision the source does not have, and snapping the
sample to the lattice says so in the data. Which cells are inside is decided by ray-casting
containment against the fetched polygon, in pure numpy: this project rejected CHIRPS,
TerraClimate and WorldClim rather than take on a GIS stack, and that decision still stands.

Which `k` of the in-country cells is decided by deterministic **farthest-point sampling** —
start at the cell nearest the polygon's area centroid, then repeatedly add the cell farthest
from everything chosen so far. No random seed and no hand-placed coordinate. An unweighted
mean over a spatial field wants a low-discrepancy sample; a clustered one silently weights
whichever corner it clustered in.

## How many points: measured on two countries, and the answer is 8

Every in-country cell was fetched from POWER for 2020 and the `k`-point country-month mean
was scored against the mean over **all** cells. Nigeria (240 cells) and the Democratic
Republic of the Congo (609 cells) — the first chosen because this document named it, the
second because it is 2.5 times the area and almost unseasonal, which turned out to matter.

```
python -I scripts/analysis/build_region_geography.py --measure-convergence NG --year 2020
python -I scripts/analysis/build_region_geography.py --measure-convergence CD --year 2020
```

Error as a percentage of the reference series' own between-month spread — i.e. sampling
error measured against the seasonal signal the covariate exists to carry:

| | | Nigeria | | | | | DRC | | | |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **k** | precip | temp | diurnal | humidity | wetness | precip | temp | diurnal | humidity | wetness |
| 1 | 74.1% | 22.2% | 69.3% | 47.0% | 87.2% | 37.6% | **110.5%** | 66.8% | 20.5% | **198.4%** |
| 2 | 27.7% | 25.3% | 16.6% | 15.9% | 12.8% | 29.0% | 35.3% | 30.7% | 36.7% | 58.8% |
| 4 | 13.0% | 9.9% | 8.4% | 10.4% | 6.7% | 26.3% | 39.7% | 31.9% | 37.2% | 31.3% |
| 6 | 15.3% | 6.4% | 5.7% | 3.3% | 7.3% | 17.2% | 19.8% | 13.0% | 31.6% | 43.7% |
| **8** | **8.7%** | **5.2%** | **3.9%** | **4.1%** | **4.3%** | **11.7%** | **21.9%** | **12.0%** | **22.3%** | **42.0%** |
| 12 | 5.5% | 4.8% | 2.4% | 3.3% | 3.7% | 6.0% | 28.2% | 13.3% | 22.1% | 26.6% |
| 16 | 5.4% | 1.5% | 6.7% | 2.4% | 6.1% | 6.1% | 18.3% | 9.5% | 16.5% | 12.9% |
| 24 | 2.2% | 4.3% | 2.2% | 1.8% | 1.7% | 3.4% | 8.3% | 4.3% | 11.0% | 13.1% |
| 32 | 2.2% | 2.7% | 2.5% | 2.0% | 2.1% | 4.5% | 12.4% | 6.8% | 11.2% | 13.0% |

The curve is not monotone past about `k = 8`, because farthest-point sampling is not nested-
optimal: the 16-point set is not the 8-point set plus eight, so a particular `k` can be
slightly worse than the one before it. That wobble *is* the floor — it is the size of the
remaining error, not a trend.

**Why `k = 8` rather than 16 or 24.** Normalised percentages make the sampling error look
like the only question, and it is not. In absolute units, with the within-country spread
beside it — the standard deviation across sample points of each point's own annual mean,
which is how much the country genuinely varies inside itself:

```
python -I scratch abs_err.py NG CD        (reproduced in the pull request; cache-only)
```

| | Nigeria | | | | DRC | | | |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| variable | err k=1 | err k=8 | err k=16 | within-country sd | err k=1 | err k=8 | err k=16 | within-country sd |
| precip, mm/day | 2.885 | 0.319 | 0.328 | 1.871 | 1.202 | 0.683 | 0.486 | 1.343 |
| mean temp, °C | 1.805 | 0.859 | 0.489 | 1.202 | 0.910 | 0.451 | 0.743 | 1.619 |
| diurnal range, °C | 0.943 | 0.494 | 0.620 | 2.452 | 1.012 | 0.386 | 0.259 | 1.755 |
| humidity, pp | 6.771 | 4.312 | 1.747 | 13.432 | 6.675 | 2.972 | 1.321 | 7.509 |
| soil wetness | 0.108 | 0.054 | 0.013 | 0.169 | 0.171 | 0.048 | 0.018 | 0.130 |

At `k = 8` the error in estimating the country mean is between a quarter and a third of the
spread the country mean is averaging over. Doubling to 16 roughly halves that error and
changes the within-country spread by exactly nothing. **More points buy precision in a
quantity that is already the wrong quantity.** Eight points over 52 countries is 416 POWER
requests; sixteen is 832, for a sharper estimate of a figure whose own definition is the
larger error.

## The inconvenient measurement, published because it is inconvenient

Compare the two countries at `k = 8`. Nigeria's worst variable is 8.7% of its seasonal
signal. The DRC's soil wetness is **42.0%** and its mean temperature **21.9%**, and the DRC
result barely improves with `k`.

The reason is in the reference rows, not the sampling. The DRC's between-month spread is
small — 2.1 °C of mean temperature against Nigeria's 5.96 °C, 0.151 of soil wetness against
0.393 — because it sits on the equator and has little season to speak of. The denominator
collapsed. Its **within-country** spread did not: 1.619 °C of temperature across its own
sample points, which is *less seasonal variation than spatial variation*.

**For an equatorial country the country mean is not a seasonal covariate at any `k`.** The
spatial heterogeneity the mean destroys is larger than the seasonal signal the mean is
supposed to carry. This is the "desert and a river delta" objection in the section above,
now with a number against it, and it is not fixed by sampling harder. Sub-national region
codes are the fix, and this release does not have them.

Note which variable the aggregation damages most: `GWETTOP`, surface soil wetness — 198% at
`k = 1` in the DRC and still 13% at `k = 32`. It is the most local of the five, which is
unsurprising for soil moisture, and it is also **the variable closest to the mechanism**: it
is the stand-in for standing water, the thing a mosquito actually breeds in. The country
mean is worst at exactly the covariate the model most needs. That should be in the report.

## Two countries are smaller than one POWER cell

```
WARNING KM is smaller than one POWER cell (1678 km2): sampled at one interior point
WARNING ST is smaller than one POWER cell (1013 km2): sampled at one interior point
```

Comoros is 1 678 km² and São Tomé and Príncipe 1 013 km²; a POWER cell in the tropics is
roughly 3 500 km². **No cell centre falls inside either**, so the containment rule correctly
returns nothing. The build does not then fall back to a coordinate from memory — it searches
the polygon's own bounding box on a progressively finer lattice (0.1° down to 0.005°) and
takes the first interior node, which is still a point derived only from the fetched
geometry. Both are flagged `smaller_than_one_power_cell`, because POWER will answer from a
cell that is mostly ocean, and that is a real property of asking a 50 km reanalysis about a
small island rather than something to smooth over.

## The antimeridian does not bite here, and a test keeps it that way

All 52 polygons were checked: the largest longitude span among them is well under 180°, and
none has a ring running from +179° to −179°. Fiji and Kiribati do; none of the 52 does. This
matters because the cell lattice is laid over the bounding box of the outer rings, so a
stitched ring would make a country's bounding box the whole Pacific. The guard is a test
(`test_no_published_region_is_stitched_across_the_antimeridian`) rather than a fix, because
there is nothing to fix for the countries in scope and a test is what notices when the region
list grows.

## POWER over IPv6: a 120-fold measurement that curl hides

`power.larc.nasa.gov` resolves to eight AAAA records before any A record. `urllib3` has no
Happy Eyeballs fallback — it tries each IPv6 address and waits for the operating system to
give up. On this machine, which has no routable IPv6:

```
requests.get(.../daily/point?parameters=T2M&...)                 → HTTP 200 in 169.62 s
the same call with the address family pinned to IPv4            → HTTP 200 in   1.41 s
curl of the identical URL                                       → HTTP 200 in   1.70 s
```

A `curl` probe cannot see this, because curl does the fallback itself. The 23 December
probes in this document were all `curl`, which is why it was not found then. At 170 s a point
the ingester is unusable: 416 points would be twenty hours.

The fix is **not** in `dse.ingest.environment`. It is a fact about this network, not about
POWER, and `build_environment_table` already takes a caller-supplied `session` precisely so
an environment workaround need not be written into the library;
`scripts/analysis/build_region_geography.power_session` pins the family and explains why.

**A defect this exposed, recorded and not fixed here.** `POWER_TIMEOUT = 120.0` does not
bound the wall time of a POWER call. `requests`' timeout is per socket operation, so a chain
of failing connects ran to 169.62 s — past the timeout — without the timeout firing, and
`tenacity` would then have retried it up to four times. The constant reads like a cap on how
long a point can take and is not one. Fixing it means bounding total elapsed time rather
than per-socket time, which is a change to the fetch layer's retry contract and belongs in
its own change, not in a geography mapping.

## What the mapping is, concretely

`data/geography/region_sampling_points.json`, loaded by `src/dse/ingest/geography.py`:

- 52 countries, each under **both** its ISO3 and its alpha-2 code, from one polygon;
- 8 sampling points each where the country has at least eight in-country cells; 394
  points in total, because five countries have fewer — Gambia 3, Rwanda 6, Solomon
  Islands 7, and Comoros and São Tomé and Príncipe 1 each as sub-cell cases;
- per region: the polygon's spherical area, how many in-country POWER cells existed to
  choose from, whether its own area centroid falls outside it, the boundary's authority, and
  the country name;
- a provenance block with the exact WFS request URL, the SHA-256 of the 36 968 658-byte
  payload every coordinate was derived from, the feature count, the derivation rule in
  words, and the back-test arm and patient counts the region list came from;
- a `refused` block: `GLOBAL` and the six WHO region codes, each with its reason.

`data/geography/region_boundaries_simplified.json` sits beside it, **for verification only**.
No sampling point is derived from it. It exists so an offline test can answer "is this
published point inside the country it names?" without the 37 MB payload or a network.

Its tolerance is adaptive, and that was forced by measurement. A fixed 0.01° (~1.1 km, fifty
times finer than the POWER cell) was tried first and **pushed one sampling point each in
Comoros, the Philippines, Sudan, Sierra Leone and Yemen outside its own country** — those
points sit near a border and simplifying the border moved it past them. The build refuses to
publish a verification file that disagrees with the mapping it verifies, so each country
gets the coarsest tolerance from 0.01° down to 0.0002° that still contains all of its own
points, and the tolerance used is published per country. In the event three countries
needed 0.002° and two needed 0.005°; the other 47 are at 0.01°, and the whole file is
70 698 vertices, down from the 2 041 134 fetched.

## Non-country region codes are refused, with the reason

`who_gho.py` publishes WHO region aggregates and a synthesised `GLOBAL` row. They get no
sampling points. A rainfall or temperature mean over Africa is not a covariate of anything:
the continent contains every climate the model is trying to tell apart, so the aggregation
would average the signal away and then present the result in the same columns as a country
figure. The refusal is stored **as data**, with its reason, and
`geography.points_for("GLOBAL")` raises `NonCountryRegionError` carrying that reason — a
subclass of `UnknownRegionError`, so nothing that already handles "no points for this
region" has to change. A reader meets a decision, not an omission.

## What this mapping still loses

Everything the section above said, undiminished. The eight points are spread by **area**, not
by population and not by where transmission happens. A well-spread sample stops the country
mean being an accident of one arbitrary location; it does not make the country mean
meaningful, and the DRC measurement is what that sentence costs. `grid_points` on every row
still says how thin the sampling was, and `candidate_cells` in the mapping now says how thin
it was *relative to what was available* — eight of 609 for the DRC.

The honest next step is not more points. It is admin-1 region codes: `Explorer:mapadmin_1_2022`
is on the same open WFS, needs no account either, and the whole of this appendix's machinery
applies to it unchanged.

## The ingester was run, twice, and this is what POWER returned

Not "it should work". Two real runs through `build_environment_table` with no shortcuts —
same schema, same aggregation, same cache — over all 52 countries and all 394 points.

```
python -I scripts/analysis/run_environment_ingest.py --start 2019 --end 2020
```

| | |
|---|---:|
| region-months returned | **1 248** over 52 regions |
| wall time | 393 s |
| `value_status == aggregated` | 1 248 |
| `value_status == missing` | 0 |
| complete months (`days_observed == days_in_month`) | 1 248 |
| partial months | 0 |
| measurements equal to `-999.0` | **0** |
| months flagged `missing` that still carry a number | **0** |

Ranges over every region-month: precipitation 0.000–38.523 mm/day, mean temperature
−1.283–33.618 °C, diurnal range 0.633–18.578 °C, humidity 13.932–92.098%, soil wetness
0.076–0.961. Every value inside `EnvironmentSchema`'s physical bounds, no nulls.
`to_annual` collapses it to 104 region-years, all with 12 months observed. Archive:
`MERRA2+POWER`.

### The `-999` handling, fired on purpose

A clean two-year window in the middle of the record proves the happy path and nothing else.
So the same run was repeated at the **edge** of POWER's record, where the research document
found the trap:

```
python -I scripts/analysis/run_environment_ingest.py --start 2026 --end 2026
```

| | |
|---|---:|
| region-months returned | **624** over 52 regions |
| complete months | 572 |
| **partial months (some days missing, still averaged)** | **52** |
| months with no usable day | 0 |
| measurements equal to `-999.0` | **0** |
| months flagged `missing` that still carry a number | **0** |

The 52 partial months are **December 2026 in every one of the 52 regions**, each with
`days_observed = 26` against `days_in_month = 31`. Reading the cached payload for Nigeria's
point at 9.5 °N 8.125 °E directly shows both mechanisms at once:

```
header fill_value: -999.0
GWETTOP, PRECTOTCORR, RH2M, T2M, T2M_MAX, T2M_MIN
  → last real day 20261226, then -999.0 on 20261227, 20261228, 20261229
  → 20261230 and 20261231 absent from the payload entirely
sources: ['MERRA2', 'GEOSIT', 'POWER']
```

So of December's 31 days, 29 came back, three of those were fill values converted to NaN
before any arithmetic, two were never reported — and the published figure is the mean of the
26 that were real, flagged as 26 of 31 rather than presented as a month. Afghanistan's
December 2026 mean temperature comes out at **2.30 °C**, not −400 °C and not a value that
merely looks odd. The archive label also changed to `GEOSIT+MERRA2+POWER`, which is the
near-real-time source the research document said recent daily data comes from; the ingester
records it per row rather than asserting MERRA-2.

Both runs' output is written to `data/interim/environment_<start>_<end>.parquet` (65 582 and
37 973 bytes), and the verbatim POWER payloads are cached under `data/external/power/`, as
the ingester intends.

### Thinnest sampling in those runs

```
COM Comoros                 1 point  of   0 in-country cells
STP Sao Tome and Principe    1 point  of   0 in-country cells
GMB Gambia                   3 points of   3
RWA Rwanda                   6 points of   6
SLB Solomon Islands          7 points of   7
BFA Burkina Faso             8 points of  73
```

Five countries are sampled at fewer than eight points because they have fewer than eight
in-country cells; the first four of those are sampled at **every** cell they have. Every
other country is eight of however many it has — eight of 609 for the DRC, which is the
number the section above is about.

## Addendum, 29 December 2026: three defects the Sonar gate and the rebuild between them found

PR #10's quality gate failed on one bug, `python:S1244` at `src/dse/ingest/geography.py:184`:
*do not perform equality checks with floating point values*, on the `if area == 0.0:` guard
standing in front of a division by `6.0 * area` in `ring_centroid`. It was not a style
finding, and chasing it down turned up two more.

### 1. The exact-equality guard, and what it let through

Auditing **all 9 626 rings** of the 52 countries' admin-0 polygons with the original
implementation:

| | rings |
|---|---|
| computed area exactly `0.0` — guard fired as intended | 41 |
| **centroid outside the ring's own bounding box** | **17** |

The worst was a 93-vertex Bangladesh ring spanning 0.0066° × 0.0032°, a Ganges-delta
sandbar roughly 700 m by 350 m, whose centroid came out at **(−667.03, 409.24)**. A
latitude of 409 is not a point on Earth. A 47-vertex neighbour gave (−630.38, 330.08), and
two short Myanmar rings gave (65.48, 6.70) and (65.41, 6.55) — the latter two are legal
coordinates roughly 3 700 km from the ring they claim to describe, which is the more
dangerous shape of the same bug.

The cause, measured with exact rational arithmetic rather than inferred: for the worst ring
the **true** shoelace area is exactly `0`, while float64 computes `-1.1368683772161603e-13`.
So `area == 0.0` never fired and the division proceeded. It is catastrophic cancellation —
at Bangladesh's coordinates the products `x_i·y_{i+1}` are of order 2 000 while their
difference is ~1e-13 of that. Translating to the ring's own mean before the shoelace sum
shrinks the spurious area to `-7.110841592199851e-19`, **159 878× smaller**, but of the 17
offenders **4 have an exactly-zero true area and 13 are real but tiny**, so translation
alone does not make the guard correct — it only shrinks the garbage denominator.

The replacement is a **validity check, not a tolerance**: translate to a local origin, then
accept the computed centroid only if it is finite *and* inside
the ring's own bounding box, with slack expressed as a fraction of that ring's own extent.
This needs no epsilon on an area in square degrees to be defended — a threshold right for
São Tomé at 1 013 km² is not obviously right for the DRC — because the area centroid of a
simple ring provably lies inside its convex hull and therefore inside its bounding box. The
fallback is the vertex mean, which is inside the convex hull by construction.

Verified against all 9 626 real rings: offenders **17 → 0**; the largest escape anywhere is
now `1.42e-14` degrees, about **1.6 nanometres**; the worst offender now returns
(90.17423, 22.32500), correctly inside its box; and the largest absolute latitude any ring
centroid reports fell from **409** to **33.83**. Two rings a naive audit still flagged are
the fallback working correctly — fully degenerate rings with zero extent in one axis, where
the vertex mean rounds a few ULPs outside a box of no height.

`ring_area_steradians` was checked and is **not** affected: it returns `-9.088e-17` on the
zero-area sliver, because it takes longitude *differences* before multiplying and is
therefore well-conditioned. This matters because the published `area_km2` uses it.

The exact-zero branch itself is gone, and that took a second pass: the first fix kept
`if area == 0.0: return fallback` in front of the division, and the gate flagged it again on
the same rule. It was redundant, which I checked rather than assumed. An exactly-zero area
divides to nan when the numerator is zero and to ±inf when it is not, and **both occur** — a
collinear sliver gives the first, a self-crossing figure-eight ring gives the second with
numerator −1.0 → −inf. The numerator is always a `numpy.float64`, never a Python float, so
the division yields a value and cannot raise `ZeroDivisionError`. Over the 9 626 rings, 36
reach that division with an exactly-zero area and removing the guard changes the result for
**none** of them. An exact float equality that decides nothing is worse than none, because
it reads as though the scale question had been answered somewhere.

One claim I made while writing those tests was wrong and is corrected here: the finiteness
check is **not** what stops an infinity being published. The bounding-box test is two-sided,
so `-inf` fails `low <= centre` rather than passing `centre <= high`, `+inf` fails the upper
bound, and every comparison against nan is false. Deleting `isfinite` does not make any test
fail. It is kept for saying plainly what it means, not because the box needs it — and the
box, not `isfinite`, is what catches the 17 real offenders, none of which is infinite.

Eight tests were added in all, and every one was shown failing against the code it guards
before the fix was restored. Two use rings quoted verbatim from the payload rather than constructed:
a 4-vertex Myanmar sliver 33 m across whose naive centroid is (65.48, 6.70), and the
47-vertex Bangladeshi sandbar whose naive centroid reports latitude 330. A Hypothesis
property asserts the convex-hull invariant over rings generated small and far from the
origin, which is the combination that causes the cancellation.

**No published coordinate moved.** The rebuild is byte-identical to the committed mapping
in every field — 394 points, 52 regions, every centroid, area, candidate count and refusal
unchanged — as the measured weights predicted, and now verified rather than asserted.

### 2. The build script's default disagreed with the file it builds

Found by rebuilding: `--points-per-region` defaulted to **6**, while the committed mapping
and the convergence measurement that chose it are **8**. Re-running the build without
arguments produced 299 points instead of 394 and dropped two points from 48 countries, in
silence — a reproducibility defect worse than the one being fixed, since it made the
published artefact unreproducible from its own script. The default is now 8, with the
measurement recorded beside it.

### 3. `payload_sha256` could never be checked

Also found by rebuilding. Two GetFeature requests 94 minutes apart returned geometry equal
feature for feature and identical `content_sha256`, yet different literal digests:
`3d5653c3…` and `765e4f37…`.

> **Correction.** An earlier version of this section offered "byte counts identical to the
> digit" as part of the evidence. That was circular: the byte count was computed by the
> broken `payload_bytes` described in §4 below, and because GeoServer's `timeStamp` is a
> fixed-width 24 characters, that figure *cannot* change whatever the response contains.
> The agreement was an artefact of the second bug, not evidence about the first. The
> conclusion stands on the digests and the unchanged geometry, which were measured
> independently. GeoServer stamps `"timeStamp":"2026-12-29T11:38:40.094Z"`
into every response, 24 characters wide, so the length never moves and the digest always
does.

That makes a digest of the literal bytes a record of a download rather than a check on a
source: a reviewer who re-fetches cannot tell *the boundaries changed* from *the clock
advanced*, which is the one question the field exists to answer. Both are now published —
`payload_sha256` with a note saying what it can and cannot do, and `content_sha256` over
the response with `timeStamp` dropped and keys sorted, together with the recipe to
recompute it. Measured across those same two fetches, `content_sha256` was
`e11e53dcb22265fc3c2993d6122160c2ec28b0eafe9fc89c4a1747529e2b4775` both times.

### 4. `payload_bytes` did not count the payload — the same defect, reached twice

I first recorded this as cosmetic and left it. That was wrong, and a review of this branch
was right to press it. `payload_bytes` was `len(json.dumps(payload))`: the length of a
*re-serialisation* with Python's default `", "` separators, not the size of anything that
was ever transmitted. Measured three ways on the cached payload:

| | bytes |
|---|---|
| literal response on disk — the bytes `payload_sha256` hashes | 36 968 658 |
| re-serialised compactly | 36 968 674 |
| **re-serialised as the field computed it — what was published** | **41 052 731** |

It is not cosmetic because of what it sits next to. `payload_sha256` *is* the digest of the
literal bytes, so the two fields described different objects: a reviewer checking the
download finds a 36.97 MB file whose digest matches and whose recorded size is 4 MB larger,
and has no way to tell which field to trust. That is precisely the defect `content_sha256`
exists to fix — a provenance field that does not describe what its name claims — and I had
just finished diagnosing it one field to the left without recognising it one field to the
right.

The fix is structural rather than a corrected expression. All three fields now come from a
single `payload_record(raw: bytes)` in `src/dse/ingest/geography.py`, which takes the
response bytes and nothing else, so the size and the digest cannot be measured on different
objects. Putting it in the library rather than the build script also brings it under
`mypy --strict`, `bandit` and the data-flow check, and lets the tests import it normally.
The published `payload_bytes` is now 36 968 658, equal to the cached file to the digit.

Two tests cover it, both shown failing against the previous code: one asserts the recorded
size counts the same bytes the digest hashes, using a fixture whose re-serialisation is
longer than its literal form; the other asserts the content digest ignores `timeStamp` *and
nothing else*, since a digest that ignored too much would agree with everything.
