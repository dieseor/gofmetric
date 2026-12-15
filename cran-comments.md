## Test environments

* local R installation (macOS arm64), R 4.6.1

## R CMD check results

0 errors | 1 warning | 1 note

W  checking whether package 'gofmetric' can be installed
   ld: warning: search path '/opt/R/arm64/lib' not found

N  checking CRAN incoming feasibility
   New submission
   URLs returning 404: https://github.com/dieseor/gofmetric and its /issues page

## Comments

This is a new submission.

The warning comes from the local linker configuration, not from the package.

The GitHub repository is currently private.
