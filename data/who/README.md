# WHO Malaria Threats Map — downloaded extract

Two databases from the *Antimalarial drug efficacy and resistance* theme of the
[WHO Malaria Threats Map](https://apps.who.int/malaria/maps/threats/), downloaded on
**26 December 2026** by the project owner. The download requires personal details and
acceptance of WHO's terms, so it cannot be automated and is not re-fetchable by a script.

| File | Rows | Years |
|---|---|---|
| `MTM_MOLECULAR_MARKER_STUDY_20261226.xlsx` | 2 993 surveys / 6 087 genotype rows | 1993–2024 |
| `MTM_THERAPEUTIC_EFFICACY_STUDY_20261226.xlsx` | 1 723 study arms | 2010–2025 |

Read by `dse.ingest.who_threats_map`. What they contain, what they reach and what they do
not is in [`docs/WHO_THREATS_MAP.md`](../../docs/WHO_THREATS_MAP.md).

## Required citation

> WHO, Malaria Threats Map, 2026, accessed 26 December 2026, with acknowledgement of the
> countries having provided the underlying data through their ministries of health and
> national malaria control programmes.

## WHO's disclaimer, as shipped in both files

> The use of all data is subject to the Terms and Conditions of use for WHO data
> compilations, aggregations, evaluations and analyses. By using the Datasets or any
> presentations of data derived from them, you agree to be bound by and adhere to these
> Terms and Conditions, as may be amended from time to time by WHO at its sole discretion.
> If any datasets are credited to a source other than WHO, then those materials are not
> covered by these Terms and Conditions, and permission should be sought from the source.
> Please acknowledge the use of these datasets by including the following reference in
> your publications: WHO, Malaria Threats Map, year, date of access, acknowledgement of
> the countries having provided the underlying data (in the event that the source refers
> to ministries of health or national malaria control programs of specific countries).
> Please note that not every contributor has allowed us to share their data. Hence some of
> the data in Malaria Threats Map is not available for download. For data extracted from
> publications, please note that when the values of relevant variables were not directly
> provided in the publications or were analyzed differently than recommended by WHO,
> values were calculated from the reported data. WHO has made a best effort to geolocate
> all the studies for which coordinate were not provided or wrong coordinates were
> provided. However, precise coordinates could not always be found. Hence the coordinates
> provided in this datasets often correspond to the closest location that could be found,
> i.e the center of the village or district.

Two consequences of that text are load-bearing and easy to skim past. **The extract is not
the whole map** — contributors who did not permit sharing are absent, so a country-year
with no survey here is not a country-year with no survey. And **coordinates are often the
nearest findable place**, not the study site, which is why the readers join on country and
year and never on latitude and longitude.
