# package_scripts.ps1

Maintainer utility to copy project scripts and generate their companion documentation. Run `./publication/package_scripts.ps1` from the original thesis project root using PowerShell. No command-line parameters or external packages.

`repoPath` is the current project root, `publishPath` the destination, `files` the eligible analysis scripts excluding installed dependency directories. `roles` supplies an explicit English purpose for every script; an unknown script name stops packaging rather than receiving a guessed purpose. `family` selects the parameter guide. `config` records source configuration/parser declarations with line numbers and `deps` records actual import statements.

The utility exports a SHA-256 script index, copies the original neural-network code and fixed split, and checks the training label file against the checksum required by the historical training code. It replaces existing package copies and README files but never edits the original scripts or inputs. Scientific parameter guides are maintained separately and copied beside each script.
