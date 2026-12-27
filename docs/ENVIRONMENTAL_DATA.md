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
