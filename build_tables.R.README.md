# build_tables.R

Maintainer export of final thesis figure tables into the public package. Requires base R only; no command-line arguments.

Run `Rscript publication/build_tables.R` from the original thesis project root. `dest` controls the output table directory; `lc` maps selected LC-MS panels to their existing source tables; `mass` assigns the plotted m/z labels to experiment-local feature IDs; `measures` and `methods` select the long-form microscopy/model outcomes. All time, unit and observation definitions are documented in `data/README.md`.

The script reads established final outputs without modifying them, exports final-value tables and `data_catalog.csv`, and checks every selected LC-MS mean/SD against the existing summaries. Re-execution replaces the package CSVs. The archived source inputs are required only for this maintainer export, not for reading the resulting tables.
