## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Test environments

* local: Linux, R 4.4.2
* win-builder: Windows, R-devel
* mac builder: macOS (aarch64), R 4.6.1
* GitHub Actions: ubuntu-latest (devel, release, oldrel-1), windows-latest (release),
  macos-latest (release)

## Notes for CRAN

* The suggested packages 'phyloregion', 'Matrix' and 'entropart' are only needed by
  mrPE() and mrHill(); their examples are wrapped in \donttest{} and their tests
  are skipped when they are not installed.
* Tests comparing mrPD with 'picante' rely on its internal random number use and
  are skipped on CRAN with skip_on_cran().