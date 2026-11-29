# Post-optimization comparison tables

Run started 2026-11-29T15:02:47.236959+00:00. Three trials per main case/backend; one per Macaulay2 control setting. Times below are medians of successful trials only. Consult REPORT.md for interpretation.

## Balanced quartics

End-to-end time includes Python imports, construction, backend startup, solving, recovery, audit, and export. Inner time covers solving/recovery.

| Variables | Gram dimension | Workflow | Target successes | End-to-end median (s) | Inner median (s) | Outcomes |
| ---: | ---: | --- | ---: | ---: | ---: | --- |
| 2 | 3 | exact | 3/3 | 2.809 | 1.442 | 3 certified |
| 2 | 3 | SDPA-GMP | 3/3 | 1.391 | 0.070 | 3 certified |
| 2 | 3 | M2-CSDP | 3/3 | 3.968 | 2.183 | 3 certified |
| 3 | 6 | exact | 3/3 | 4.797 | 3.463 | 3 certified |
| 3 | 6 | SDPA-GMP | 3/3 | 1.249 | 0.085 | 3 certified |
| 3 | 6 | M2-CSDP | 3/3 | 2.658 | 1.418 | 3 certified |
| 4 | 10 | exact | 3/3 | 14.030 | 12.708 | 3 certified |
| 4 | 10 | SDPA-GMP | 3/3 | 1.407 | 0.156 | 3 certified |
| 4 | 10 | M2-CSDP | 3/3 | 2.807 | 1.447 | 3 certified |
| 5 | 15 | exact | 3/3 | 45.936 | 44.423 | 3 certified |
| 5 | 15 | SDPA-GMP | 3/3 | 1.866 | 0.384 | 3 certified |
| 5 | 15 | M2-CSDP | 3/3 | 3.174 | 1.685 | 3 certified |

## Scaled quartics

End-to-end time includes Python imports, construction, backend startup, solving, recovery, audit, and export. Inner time covers solving/recovery.

| Variables | Gram dimension | Workflow | Target successes | End-to-end median (s) | Inner median (s) | Outcomes |
| ---: | ---: | --- | ---: | ---: | ---: | --- |
| 2 | 3 | exact | 3/3 | 3.736 | 2.462 | 3 certified |
| 2 | 3 | SDPA-GMP | 3/3 | 1.351 | 0.073 | 3 certified |
| 2 | 3 | M2-CSDP | 3/3 | 2.556 | 1.422 | 3 certified |
| 3 | 6 | exact | 0/3 | -- | -- | 3 resource_limit |
| 3 | 6 | SDPA-GMP | 3/3 | 1.351 | 0.104 | 3 certified |
| 3 | 6 | M2-CSDP | 3/3 | 2.706 | 1.389 | 3 certified |
| 4 | 10 | exact | 0/3 | -- | -- | 3 resource_limit |
| 4 | 10 | SDPA-GMP | 3/3 | 1.557 | 0.227 | 3 certified |
| 4 | 10 | M2-CSDP | 3/3 | 2.761 | 1.429 | 3 certified |

## Absolute gap target 1e-35

Exact time includes solve and its certificate check. GMP time includes native execution plus rational projection/certification. These are inner timings, not the end-to-end timings above; common imports and extra audits are excluded.

| Case | Workflow | Certificates | Median (s) | Min--max (s) |
| --- | --- | ---: | ---: | --- |
| sqrt2 | exact | 3/3 | 7.7240 | 7.6155--7.7417 |
| sqrt2 | SDPA-GMP | 3/3 | 0.0623 | 0.0581--0.0688 |
| sos_12 | exact | 3/3 | 15.7129 | 15.4144--15.9552 |
| sos_12 | SDPA-GMP | 3/3 | 0.0777 | 0.0718--0.0856 |
| rotated_sos_6 | exact | 3/3 | 20.7597 | 12.0766--24.2113 |
| rotated_sos_6 | SDPA-GMP | 3/3 | 0.3544 | 0.0561--0.4119 |

## Macaulay2/CSDP controls

Exact SOS success means polynomial identity and PSD, not necessarily trace optimality.

| Scale exponent | Setting | Backend status | Exact SOS | Trace error |
| ---: | --- | --- | --- | --- |
| 0 | rotated-trace-raw-round3 | SDP solved, primal-dual feasible | True | 0 |
| 0 | rotated-feas-raw-round3 | SDP solved, primal-dual feasible | True | 2 |
| 0 | rotated-trace-normalized-round3 | SDP solved, primal-dual feasible | True | 0 |
| 0 | rotated-feas-normalized-round3 | SDP solved, primal-dual feasible | True | 2 |
| 0 | rotated-trace-raw-round20 | SDP solved, primal-dual feasible | True | 0 |
| 0 | rotated-feas-normalized-round20 | SDP solved, primal-dual feasible | True | 2561181/1310720 |
| 0 | original-trace-raw-round3 | SDP solved, primal-dual feasible | True | 0 |
| 0 | original-feas-raw-round3 | SDP solved, primal-dual feasible | True | 1/2 |
| 6 | rotated-trace-raw-round3 | SDP solved, dual infeasible | False | -- |
| 6 | rotated-feas-raw-round3 | SDP solved, primal-dual feasible | False | -- |
| 6 | rotated-trace-normalized-round3 | SDP solved, primal-dual feasible | False | -- |
| 6 | rotated-feas-normalized-round3 | SDP solved, primal-dual feasible | False | -- |
| 6 | rotated-trace-raw-round20 | SDP solved, dual infeasible | False | -- |
| 6 | rotated-feas-normalized-round20 | SDP solved, primal-dual feasible | False | -- |
| 6 | original-trace-raw-round3 | SDP solved, primal-dual feasible | True | 0 |
| 6 | original-feas-raw-round3 | SDP solved, primal-dual feasible | False | -- |
| 12 | rotated-trace-raw-round3 | SDP solved, dual infeasible | False | -- |
| 12 | rotated-feas-raw-round3 | SDP solved, primal-dual feasible | False | -- |
| 12 | rotated-trace-normalized-round3 | SDP solved, primal-dual feasible | False | -- |
| 12 | rotated-feas-normalized-round3 | SDP solved, primal-dual feasible | False | -- |
| 12 | rotated-trace-raw-round20 | SDP solved, dual infeasible | False | -- |
| 12 | rotated-feas-normalized-round20 | SDP solved, primal-dual feasible | False | -- |
| 12 | original-trace-raw-round3 | SDP solved, primal-dual feasible | True | 0 |
| 12 | original-feas-raw-round3 | SDP solved, primal-dual feasible | False | -- |
