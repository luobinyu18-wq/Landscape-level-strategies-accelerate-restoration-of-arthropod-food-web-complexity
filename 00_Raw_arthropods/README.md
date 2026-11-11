# Arthropod abundance and body length

`data/Arthropod_abundance_body_length.csv` contains 503 records from 70 plots, with two identifiers followed by 70 abundance/body-length pairs.

- `Taxon name`: taxonomic label at the available level of identification.
- `Taxon_ID`: unique taxonomic-record key; repeated Latin labels retain separate keys.
- `<plot>_Total`: abundance, including the study's sampling conversions.
- `<plot>_Mean_body_length_mm`: mean body length in millimetres.

Mean length is the unweighted arithmetic mean of available positive numeric length entries.

Select `_Total` columns for abundance analyses. Plot metadata and model-ready responses are in `../01_Primary_recovery/sources/`.
