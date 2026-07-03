# Web-based network and TF analyses

The following analyses were performed using web resources and Cytoscape, not R:

- STRING/PPI network query for BAG2-related protein interactions
- CTD chemical-gene interaction query for BAG2
- miRDB predicted miRNAs targeting BAG2
- transcription-factor prediction, including ChEA3-style candidate TF lookup
- Cytoscape network visualization and layout refinement

Because these steps were not produced by executable R code, no script is placed
under `github/scripts/` for this part. For GitHub upload, keep these results as
exported web-result tables, Cytoscape session files, or figure source files if
the journal/reviewer asks for them. They should be described in the manuscript
Methods as web/database analyses rather than local R workflows.

Original local files reviewed during code cleanup included:

- `GEO bag2/PPI/*`
- `GEO bag2/Transcription Factor Prediction.R`
- `R/Transcription Factor Prediction.R`

The two transcription-factor R files were exploratory correlation plotting
helpers after web prediction, not the primary TF prediction workflow.
