# Published benchmark data

Store only source-derived CSV files here. Every file must have a sidecar JSON
with `doi`, `source_url`, `figure_or_table`, `digitisation_method`, `units`,
`uncertainty` and `license`. Required benchmark families are Kirmani 2024
(triple-cation, 60 keV/1 MeV), Adhikari 2025/2026 (Sb2S3/Sb2(S,Se)3, 100/300
keV), and Bowman 2020 (perovskite/Si-SHJ, 68 MeV).

`kirmani_2024_table1.csv` is a source-derived transcription of Table 1 from
DOI 10.1038/s41467-024-44876-1. It contains PCE remaining factors but no DDD
values; DDD must be filled only after matching the SRIM/Geant4 dose definition.
