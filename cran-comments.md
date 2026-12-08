## Test environment

- macOS 27.2.1 (arm64), R 4.6.1
- Full `R CMD check --as-cran`, including CRAN incoming checks and the PDF and HTML manuals

## R CMD check results

0 errors, 0 warnings, 1 NOTE.

This is the first CRAN submission. The incoming check also reports HTTP 404 for the GitHub repository and issue tracker because the repository is currently private.

## Checks pending before submission

- Run the GitHub Actions matrix, including R 4.1.0, Windows release and R-devel. Its checks omit the manuals and CRAN incoming checks.
- Check the source tarball with Windows R-devel on Win-builder.
- Recheck the repository URLs after they are accessible and update these comments with the final results.
