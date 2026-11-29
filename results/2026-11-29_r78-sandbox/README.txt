Sandbox of 2026-11-29 (R78): two records derived from the repository for the write-up of the five-party catalogue.
Nothing in data/ or in earlier results changed; the counts are those of results/2026-11-29_r77-sandbox (1,915,914
excluded / 1,032 known / 760 undecided orbits of the R30 list).  Gate G64 rebuilds both records with the scripts that
wrote them and compares them with these files.

row_history.json       scripts/s45_row_history.py on results/2026-11-29_r77-sandbox/undecided_reps.npy: for each of the
                       760 undecided rows (its index in that list, R30 row, N and whether it has a forced triple), every
                       laptop realisation search since a2-long (2026-11-17) that reached it, 32 runs of 26 jobs (a2-long
                       ... s44-e, from jobs.json and the job folders; the rows of each job matched by the ray): job,
                       kind (s16 graph-state annealing, s41 CSS search, s44 fixed-structure CSS search), lambda, seconds
                       spent on the row, number of searches and best residual; and the verdicts of E2 at maxsize 2 with
                       nested pairs (ci2-ingleton2) and at maxsize 3 (ci3), feasible for every row.  The seconds are a
                       lower bound: searches before a2-long (server and sandbox) and sandbox searches of later rounds
                       are not included, and every row also passed the single-common-information tests of R28-R30.  By
                       band: N = 22-32: 235 rows, CSS hours per row median 3.5 and at most 21.5, best CSS residual 1 for
                       17; N = 33-40: 371 rows, CSS hours per row median 0.083 and at most 4.833; N = 41-64: 154 rows,
                       CSS hours per row median 0.083 and at most 0.333.  The 17 rows at best CSS residual 1 are R30
                       rows 48, 57, 303, 304, 326, 410, 621, 648, 694, 718, 749, 834, 856, 998, 1052, 1076 and 1094.
row_history.csv        one line per row: the seconds and best residuals by kind and lambda, the number of searches and
                       the two E2 verdicts.
ci2_inequalities.json  scripts/s46_ci2_inequalities.py with results/2026-11-29_r77-sandbox/status.json: the four forms
                       of the exclusions with two common informations (R56: R30 rows 810, 962 and 1146; R57: R30 row
                       885), each certificate re-checked exactly (epr1kit.stabcert.verify_exclusion_ci2), written out in
                       S(X) notation with its two common informations; value -2 on the excluded ray; S6 orbits of sizes
                       720, 720, 720 and 360, none of them that of a class of data/s17_ineq_classes.npy,
                       data/s22_ineq_classes.npy or data/s22_ineq_classes_a2i.npy; valid on every known realisable
                       vector.  Facet test (as in scripts/s19_facet_check.py): the forms that exclude R30 rows 810 and
                       962 have tight rank 30 on the S6 images of the 755 orbits known for every local dimension
                       together with the 760 six-qubit graph states, so they define facets of the stabilizer cone of
                       every prime local dimension (for which the certificates prove them valid) and of the qubit cone;
                       the other two have tight ranks 25 and 29 (undecided).  No S6 image of the four cuts any of the
                       760 undecided rows.
ci2_inequalities.txt   the same, to read.

Re-check: python3 selftest.py (gate G64).
Scripts used in the sandbox (bundle EPR1_r78_sandbox_2026-11-29.zip, sha256
11c4f134f29d75990bdc0649328a32425047e79be8b50e0f78799218cef2a1ad, kept by the authors): this README writer and the
cross-checks; the two scripts above are in scripts/.
