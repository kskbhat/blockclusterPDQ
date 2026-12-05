## Submission

This is a new submission.

## Test environments

* local: Ubuntu 24.04, R 4.3.3
* GitHub Actions: windows-latest (R release), macos-latest (R release),
  ubuntu-latest (R devel, release, oldrel-1)
* win-builder (R-devel, R-release)
* mac-builder (R-release, macOS arm64)

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

mac-builder (R 4.6.1, macOS arm64): Status OK.
win-builder (R-devel and R 4.6.2): 1 NOTE (new submission; author names
flagged as possible misspellings).

## Notes for the reviewer

* Words flagged as possibly misspelled in DESCRIPTION (Bissiri, Govaert,
  Iyigun, Nadif, Plummer) are author names of the cited references.
* Examples that run a Markov chain take more than 5 seconds and are wrapped
  in `\donttest{}`.
