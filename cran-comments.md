## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.
* 'clade' (possibly misspelled in DESCRIPTION) is a correct technical term
  (a group of species descended from a common ancestor).

## Test environments

* local: Linux, R 4.4.2
* local: Linux, R 4.4.2, without the suggested package 'phyloregion'
* win-builder: Windows, R-devel
* mac builder: macOS (aarch64), R 4.6.1
* GitHub Actions: ubuntu-latest (devel, release, oldrel-1), windows-latest (release),
  macos-latest (release)

## Notes for CRAN

* The suggested packages 'phyloregion' and 'Matrix' are only needed by mrPE();
  its examples are wrapped in \donttest{} and its tests are skipped when they
  are not installed.
* Tests comparing mrPD with 'picante' rely on its internal random number use and
  are skipped on CRAN with skip_on_cran().