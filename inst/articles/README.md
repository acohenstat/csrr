# csrr articles

These analysis documents are shipped as package articles in version 0.0.7.3
rather than as formal R package vignettes.

This is intentional for the validation build: it avoids an install-time
vignette-directory failure while preserving the Tecator and simulation
reproducibility documents.

Formal package vignettes can be restored after the core package passes
`R CMD check` cleanly.
