## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Test environments

* local: Linux, R 4.4.2
* local: Linux, R 4.4.2, without the suggested packages 'entropart' and 'phyloregion'
  (the R-hub 'nosuggests' platform could not be used: the installation of the
  dependency 'ape' failed on the R-hub server, before the package was checked).
* win-builder: Windows, R-devel
* mac builder: macOS (aarch64), R 4.6.1
* GitHub Actions: ubuntu-latest (devel, release, oldrel-1), windows-latest (release),
  macos-latest (release)
* R-hub: linux (R-devel), windows (R-devel), macos-arm64 (R-devel) 

## Notes for CRAN

* The suggested packages 'phyloregion', 'Matrix' and 'entropart' are only needed by
  mrPE() and mrHill(); their examples are wrapped in \donttest{} and their tests
  are skipped when they are not installed.
* Tests comparing mrPD with 'picante' rely on its internal random number use and
  are skipped on CRAN with skip_on_cran().