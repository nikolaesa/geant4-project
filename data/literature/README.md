# Published benchmark data

Store only source-derived CSV files here. Every file must have a sidecar JSON
with `doi`, `source_url`, `figure_or_table`, `digitisation_method`, `units`,
`uncertainty` and `license`. Required benchmark families are Kirmani 2024
(triple-cation, 60 keV/1 MeV), Adhikari 2025/2026 (Sb2S3/Sb2(S,Se)3, 100/300
keV), and Bowman 2020 (perovskite/Si-SHJ, 68 MeV).

`kirmani_2024_table1.csv` is a source-derived transcription of Table 1 from
DOI 10.1038/s41467-024-44876-1. It contains PCE remaining factors but no DDD
values; DDD must be filled only after matching the SRIM/Geant4 dose definition.

`adhikari_2025_supporting_tables_s1_s4.csv` is a source-derived transcription
of the user-supplied Supporting Information, not a digitisation of a boxplot.
It retains PCE before/after and the reported dispersion.  DDD is included only
for Sb₂S₃ because the article reports its SR-NIEL-7 values.  The mixed
Sb₂(S,Se)₃ rows deliberately have no DDD: the authors do not disclose the
S/Se composition needed to reproduce its NIEL.
