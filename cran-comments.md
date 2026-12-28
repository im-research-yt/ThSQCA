## Submission notes

This is ThSQCA 2.1.0, a feature release that follows 2.0.9 by about three months. It collects the changes that I deferred while making the corrective 2.0.x releases, as I said in the comments for 2.0.9.

The solutions and fit measures (`inclS`, `covS`) returned by the sweep functions (`otSweep()`, `ctSweepS()`, `ctSweepM()`, `dtSweep()`) are unchanged. I compared 2.1.0 with 2.0.9 on 300 randomly generated analyses (4,068 threshold settings) on Linux and on 50 analyses on Windows: every result was identical, except that settings where every configuration is used are now labelled as a trivial solution instead of "No solution". The main changes are:

* Each summary table has two new columns, `status` and `reason`, so that settings without a solution, trivial solutions, QCA errors and time-outs can be told apart.
* Within one call, settings that produce exactly the same binarized data reuse the first result. A large `dtSweep()` grid ran about 7 times faster with identical output.
* The sweep functions gain a `timeout` argument (default `NULL`, no limit). With a number of seconds, `QCA::minimize()` runs in a separate process through `callr`, which is a new suggested package and is used only when `timeout` is set.
* `dtSweep()` gains `thrX_default` and `verbose`, and `ctSweepM()` gains `verbose`.
* The terms common to all minimal solutions are now called "common product terms" instead of "essential prime implicants", because the two can differ. `identify_common_terms()` and `extract_mode = "common"` are new; `identify_epi()` and `extract_mode = "essential"` are kept and return the same values as before.
* Several bugs in reports and in `print()` were fixed, and the citation of the methodology paper now includes its volume and pages.

New arguments were added at the end of the argument lists, and no exported function or argument was removed or renamed. Details are in NEWS.md.

## Test environments

* Local: Windows 11 x64, R 4.6.1 (`R CMD check --as-cran`)
* Local: Ubuntu 24.04, R 4.3.3 (`R CMD check --as-cran`)

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  Number of updates in past 6 months: 8

  This is informational. The earlier releases in this period were corrective 2.0.x releases. This release batches the remaining changes, and I plan to keep future releases infrequent.

## Reverse dependencies

There are currently no reverse dependencies on CRAN.
