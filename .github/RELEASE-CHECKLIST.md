# csrr 0.1.0 release checklist

## Required metadata before public release

- [x] Maintainer email set to `acohen@uwf.edu`.
- [ ] Replace `PACKAGE_URL_PLACEHOLDER` in `inst/CITATION`.
- [ ] Add `URL:` and `BugReports:` fields to `DESCRIPTION` after the GitHub
      repository URL is final.
- [x] Package authorship: Achraf Cohen (creator/maintainer, listed first) and L. H. Kuo (co-author).

## Validation

- [ ] `devtools::document()`
- [ ] `devtools::test(reporter = "summary")`
- [ ] `devtools::check()` returns 0 errors, 0 warnings, 0 notes.
- [ ] `devtools::build()` succeeds.
- [ ] Install the built tarball in a clean R session.
- [ ] Run Tecator reproduction article.
- [ ] Run known-truth simulation article.
- [ ] Confirm GitHub Actions passes on macOS, Windows, and Ubuntu.

## Release

- [ ] Commit clean release candidate.
- [ ] Tag `v0.1.0`.
- [ ] Create GitHub Release.
- [ ] Archive release with Zenodo if DOI is desired.
- [ ] Link package release from Paper 2 reproducibility statement.
- [ ] Decide whether to submit `0.1.0` or a later maintenance release to CRAN.
