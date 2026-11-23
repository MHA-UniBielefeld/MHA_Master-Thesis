# validate_tables.R

Run `Rscript publication/validate_tables.R` from the thesis root, or `Rscript validate_tables.R` from this package. Requires base R only; no command-line parameters. The script reads publication tables without changing them.

Checks: table catalog row counts; English snake_case schemas; absence of modification-log columns; unique chamber/frame/measurement keys; reconstruction of microscopy and selected PET mean/SD summaries; counting-method errors from matched image predictions; the 2,208/506/505 chamber-disjoint CNN split; and all figure-to-table links. Numerical comparisons use relative tolerance 10^-10. A failure stops execution; success prints PASS.
