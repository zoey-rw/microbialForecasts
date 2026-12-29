# Microbial sequence processing → modeling inputs

How the soil-microbiome modeling inputs (`data/clean/phyloseq_{16S,ITS}.rds` and
`data/clean/groupAbundances_{16S,ITS}_2023.rds`) are produced from NEON amplicon data.

## Lineage

```
raw reads ──DADA2──▶ per-era ASV tables ──rAnomaly──▶ per-era taxonomy
   (recent + legacy, separate primers)                 (+ functional groups)
                       │                                      │
                       └──────────────┬───────────────────────┘
                                      ▼
                 01_build_phyloseq_{16S,ITS}.R   (merge recent+legacy)
                                      ▼
                        data/clean/phyloseq_{16S,ITS}.rds
                                      ▼
              02_build_groupAbundances_{16S,ITS}.R   (top-20 + "other")
                                      ▼
                 data/clean/groupAbundances_{16S,ITS}_2023.rds
                                      ▼
                 prepBetaRegData()  →  NIMBLE models (01_fitModels)
```

The **recent** (post-2015 primers) and **legacy** (pre-2015 primers) data are sequenced and
taxonomically assigned separately, so each amplicon has two ASV tables and two taxonomy tables
that are merged here. The merged ASV count equals the sum of the two eras (16S: 41,311 + 16,897 =
58,208; ITS: 61,352 + 7,226 = 68,578).

## Scripts

| Script | Produces |
|--------|----------|
| `sequence_processing/16S/01_build_phyloseq_16S.R`  | `phyloseq_16S.rds` (merge + bacterial functional groups) |
| `sequence_processing/16S/02_build_groupAbundances_16S.R` | `groupAbundances_16S_2023.rds` |
| `sequence_processing/ITS/01_build_phyloseq_ITS.R`  | `phyloseq_ITS.rds` (merge; taxonomy + guilds carried forward) |
| `sequence_processing/ITS/02_build_groupAbundances_ITS.R` | `groupAbundances_ITS_2023.rds` |
| `sequence_processing/validate_reproduction.R` | PASS/FAIL check of rebuilt vs committed outputs |
| `R/bacterial_functional_groups.R` | `createTaxFunction` / `addBacterialFunction` helpers |

Run from the repo root, in order, e.g.:

```bash
Rscript data_construction/microbe/sequence_processing/16S/01_build_phyloseq_16S.R
Rscript data_construction/microbe/sequence_processing/16S/02_build_groupAbundances_16S.R
# then ITS 01 + 02, then:
MF_REBUILD_DIR=data/clean Rscript data_construction/microbe/sequence_processing/validate_reproduction.R
```

## Reproducible locally vs upstream provenance

- **Reproducible here:** the recent+legacy merge, NEON sample metadata, bacterial functional-group
  assignment (16S), and the per-rank top-20 abundance tables. Building into a scratch dir and running
  `validate_reproduction.R` confirms these match the committed `data/clean/` objects bit-for-bit.
- **Upstream provenance (not re-run):** DADA2 ASV inference and rAnomaly taxonomy assignment need HPC
  reference databases; ITS fungal-guild assignment (`assign_fungal_guilds`) queries a remote FUNGuild
  snapshot and is not bit-reproducible, so the ITS taxonomy + guild columns are carried forward from
  the committed phyloseq by ASV sequence.

## Inputs

The per-era ASV tables and taxonomy CSVs are large and not committed; set `MF_PREP_INPUTS` to the
directory holding them (see `microbial_prep_inputs/PROVENANCE.md` for their SCC origin and md5s).
Functional-group reference tables live in `data/reference_data/`; the 2021 functional-group abundance
tables (`{cal,val}_groupAbundances_{16S,ITS}_2021.rds`) are in `data/clean/`.

Set `MF_PREP_OUTDIR` to write the rebuilt objects to a scratch dir instead of `data/clean/`.
