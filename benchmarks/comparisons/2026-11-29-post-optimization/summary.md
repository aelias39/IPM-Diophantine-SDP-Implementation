# Post-optimization comparison tables

Measured November 29, 2026. Three trials per main case/backend; one per Macaulay2 control setting. Times below are medians of successful trials only. Consult REPORT.md for interpretation.

## Balanced quartics

End-to-end time includes Python imports, construction, backend startup, solving, recovery, audit, and export. Inner time covers solving/recovery.

| Variables | Gram dimension | Workflow | Target successes | End-to-end median (s) | Inner median (s) | Outcomes |
| ---: | ---: | --- | ---: | ---: | ---: | --- |
| 2 | 3 | exact | 3/3 | 1.796 | 0.880 | 3 certified |
| 2 | 3 | SDPA-GMP | 3/3 | 0.767 | 0.035 | 3 certified |
| 2 | 3 | M2-CSDP | 3/3 | 2.154 | 0.864 | 3 certified |
| 3 | 6 | exact | 3/3 | 3.786 | 3.048 | 3 certified |
| 3 | 6 | SDPA-GMP | 3/3 | 0.921 | 0.103 | 3 certified |
| 3 | 6 | M2-CSDP | 3/3 | 1.653 | 0.902 | 3 certified |
| 4 | 10 | exact | 3/3 | 11.352 | 10.467 | 3 certified |
| 4 | 10 | SDPA-GMP | 3/3 | 1.437 | 0.092 | 3 certified |
| 4 | 10 | M2-CSDP | 3/3 | 2.728 | 1.562 | 3 certified |
| 5 | 15 | exact | 3/3 | 31.618 | 30.459 | 3 certified |
| 5 | 15 | SDPA-GMP | 3/3 | 1.228 | 0.202 | 3 certified |
| 5 | 15 | M2-CSDP | 3/3 | 2.278 | 1.066 | 3 certified |

## Scaled quartics

End-to-end time includes Python imports, construction, backend startup, solving, recovery, audit, and export. Inner time covers solving/recovery.

| Variables | Gram dimension | Workflow | Target successes | End-to-end median (s) | Inner median (s) | Outcomes |
| ---: | ---: | --- | ---: | ---: | ---: | --- |
| 2 | 3 | exact | 3/3 | 3.181 | 2.202 | 3 certified |
| 2 | 3 | SDPA-GMP | 3/3 | 0.875 | 0.050 | 3 certified |
| 2 | 3 | M2-CSDP | 3/3 | 2.469 | 0.967 | 3 certified |
| 3 | 6 | exact | 0/3 | -- | -- | 3 resource_limit |
| 3 | 6 | SDPA-GMP | 3/3 | 1.074 | 0.083 | 3 certified |
| 3 | 6 | M2-CSDP | 3/3 | 1.807 | 0.923 | 3 certified |
| 4 | 10 | exact | 0/3 | -- | -- | 3 resource_limit |
| 4 | 10 | SDPA-GMP | 3/3 | 0.872 | 0.114 | 3 certified |
| 4 | 10 | M2-CSDP | 3/3 | 2.001 | 0.898 | 3 certified |

## Absolute gap target 1e-35

Exact time includes solve and its certificate check. GMP time includes native execution plus rational projection/certification. These are inner timings, not the end-to-end timings above; common imports and extra audits are excluded.

| Case | Workflow | Certificates | Median (s) | Min--max (s) |
| --- | --- | ---: | ---: | --- |
| sqrt2 | exact | 3/3 | 4.9566 | 4.8009--5.1103 |
| sqrt2 | SDPA-GMP | 3/3 | 0.0345 | 0.0328--0.0469 |
| sos_12 | exact | 3/3 | 8.8192 | 8.8094--8.9973 |
| sos_12 | SDPA-GMP | 3/3 | 0.0606 | 0.0409--0.2064 |
| rotated_sos_6 | exact | 3/3 | 14.7874 | 14.5439--14.9045 |
| rotated_sos_6 | SDPA-GMP | 3/3 | 0.0611 | 0.0469--0.1296 |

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
