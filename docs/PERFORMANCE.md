# Speed and memory

The Rust release build is compared with OSQP 1.0.0 on one machine.
The C library uses the builtin algebra, double precision and 64-bit indices.
One C build uses `-O2 -ffp-contract=off`. The other uses `-O3 -ffp-contract=off`.

The timed numbers below are from before the change that shares the matrix patterns and
drops the second KKT matrix. After that change, the 315 real runs were read once each on
another machine, a cloud container with gcc 13.3.0: the Rust peak was at most 1.2 times
the C -O2 peak, and Q25FV47 polish fell to about 12900 KiB. A new timed run has not been made.

## Method

Each program reads one case, then a monotonic clock covers setup and another covers solve.
Rust, C at -O2 and C at -O3 run in a rotating order, with one warm-up and ten timed runs, one thread and nice 19.
Peak resident memory is the median of the ten readings of `/usr/bin/time -f %M`, in KiB.
A real pair is timed when the C solve at -O2 takes at least 1 ms and the three programs agree on the iteration count and on a hash of the bits of x.
The table gives Rust divided by C. Minimum and maximum times are in `reference/perf/speed_vs_c.json`.

## How to rerun

Use one host for both the baseline and the changed source. Install stable Rust,
gcc, CMake, GNU time and Python with SciPy first. From the repository root, run:

```sh
bash scripts/speed_run.sh "/tmp/osqp-hotpath-runs/before-$(date -u +%Y%m%dT%H%M%SZ)" \
    /tmp/osqp-hotpath-before
```

Use `after` in both paths for the changed source. The script holds
`flock ~/.heavy.lock`, builds both C drivers and the Rust release example,
fetches the hash-pinned real cases, generates the six scaling cases, checks
the timing harness against itself, and makes two measurements. It saves both
raw JSON files, logs, compiler versions, the source commit, CPU information,
and a combined table in the output directory. Keep the output directory for
each run; an existing measurement is never overwritten. For a source archive,
set `OSQP_SPEED_COMMIT` to the archived commit. The script must be copied into
older baseline archives that predate it.

## Machine

CPU: Intel Xeon E5-2620 v3 at 2.40 GHz, 12 logical CPUs. Linux kernel 7.0.0-44-generic.
rustc: rustc 1.99.1 (58cf8f9c3 2026-10-13)
gcc: gcc (Ubuntu 15.2.0-16ubuntu1) 15.2.0
Commit 631570c2 plus the backward-solve change in `src/qdldl.rs` (sha256 69e4c6be7e528504).
Load average before the first run: 0.66, 0.19, 0.10.
Load average before the second run: 1.00, 1.00, 1.00.

## Before and after

The same script ran on the same machine and compilers, before the change at commit
`aa28044a` and after the backward-solve change. Each cell is the minimum, the median
and the maximum of Rust divided by C at -O2.

| Source | Setup | Solve | Memory |
| --- | --- | --- | --- |
| Before (244 pairs) | 1.125, 1.303, 1.489 | 1.159, 1.731, 1.937 | 1.040, 1.234, 1.842 |
| After (246 pairs) | 1.033, 1.243, 1.485 | 0.863, 1.220, 1.474 | 1.006, 1.175, 1.729 |

The solve median on the 243 pairs of the previous measurement is 1.220.
Those 243 pairs keep the same iteration count, status and hash of x.
Three pairs joined the timed set because the C solve at -O2 is at least 1 ms:
`DUALC2__defaults`, `DUALC2__tolerances` and `GOULDQP3__defaults`.
The median solve ratio of 1.30 is met. The memory ratio of 1.50 is not.

## Remaining costs

Peak memory is the missed target. These five pairs are the largest Rust / C -O2
memory ratios. The KiB values are the median peak resident set from this run.

| Pair | Rust KiB | C -O2 KiB | Ratio | KiB above 1.50 |
| --- | ---: | ---: | ---: | ---: |
| Q25FV47__polish | 22090 | 12778 | 1.729 | 2923 |
| QSHELL__polish | 14498 | 9002 | 1.611 | 995 |
| PRIMAL3__polish | 9234 | 5920 | 1.560 | 354 |
| Q25FV47__tolerances | 14802 | 9716 | 1.523 | 228 |
| Q25FV47__defaults | 14792 | 9720 | 1.522 | 212 |

The largest case, `qp_n10000`, spends its samples in setup factorisation.
That profile does not explain these memory ratios.
A separate run released the polish matrix before the factor.
The Q25FV47 polish median moved from 22070 KiB to 21992 KiB.
QSHELL polish moved from 14502 KiB to 14498 KiB, and PRIMAL3 polish from 9232 KiB to 9230 KiB.
That run is not in this tree. The gap on Q25FV47 polish is 2923 KiB.

## Ranges

Each cell is the minimum, the median and the maximum of that ratio over the timed pairs.

| Ratio | Setup | Solve | Memory |
| --- | --- | --- | --- |
| Rust / C -O2 | 1.033, 1.243, 1.485 | 0.863, 1.220, 1.474 | 1.006, 1.175, 1.729 |
| Rust / C -O3 | 1.044, 1.285, 1.476 | 0.924, 1.313, 1.623 | 1.004, 1.174, 1.730 |

## Pairs

| Pair | Setup /O2 | Solve /O2 | Memory /O2 | Setup /O3 | Solve /O3 | Memory /O3 |
| --- | --- | --- | --- | --- | --- | --- |
| AUG3D__defaults | 1.249 | 1.196 | 1.225 | 1.291 | 1.258 | 1.217 |
| AUG3D__tolerances | 1.250 | 1.206 | 1.214 | 1.280 | 1.266 | 1.225 |
| AUG3D__polish | 1.251 | 1.277 | 1.266 | 1.284 | 1.307 | 1.265 |
| AUG3DC__defaults | 1.251 | 1.199 | 1.230 | 1.282 | 1.258 | 1.231 |
| AUG3DC__tolerances | 1.251 | 1.208 | 1.225 | 1.281 | 1.270 | 1.220 |
| AUG3DC__polish | 1.249 | 1.283 | 1.268 | 1.281 | 1.314 | 1.267 |
| AUG3DCQP__defaults | 1.248 | 1.244 | 1.249 | 1.284 | 1.295 | 1.245 |
| AUG3DCQP__tolerances | 1.243 | 1.238 | 1.245 | 1.275 | 1.294 | 1.237 |
| AUG3DCQP__polish | 1.249 | 1.273 | 1.265 | 1.279 | 1.311 | 1.266 |
| AUG3DQP__defaults | 1.254 | 1.239 | 1.237 | 1.285 | 1.295 | 1.241 |
| AUG3DQP__tolerances | 1.247 | 1.237 | 1.244 | 1.282 | 1.291 | 1.252 |
| AUG3DQP__polish | 1.250 | 1.267 | 1.233 | 1.284 | 1.306 | 1.232 |
| CONT-050__defaults | 1.282 | 1.132 | 1.200 | 1.286 | 1.164 | 1.200 |
| CONT-050__tolerances | 1.288 | 1.161 | 1.218 | 1.295 | 1.188 | 1.220 |
| CONT-050__polish | 1.278 | 1.260 | 1.230 | 1.282 | 1.263 | 1.231 |
| CVXQP1_M__defaults | 1.356 | 1.158 | 1.112 | 1.361 | 1.178 | 1.118 |
| CVXQP1_M__tolerances | 1.352 | 1.131 | 1.124 | 1.354 | 1.150 | 1.118 |
| CVXQP1_M__polish | 1.360 | 1.188 | 1.141 | 1.354 | 1.202 | 1.150 |
| CVXQP1_S__defaults | 1.278 | 1.251 | 1.061 | 1.292 | 1.367 | 1.073 |
| CVXQP1_S__tolerances | 1.244 | 1.258 | 1.086 | 1.268 | 1.375 | 1.061 |
| CVXQP1_S__polish | 1.246 | 1.272 | 1.044 | 1.279 | 1.365 | 1.047 |
| CVXQP2_M__defaults | 1.346 | 1.185 | 1.124 | 1.351 | 1.206 | 1.118 |
| CVXQP2_M__tolerances | 1.339 | 1.167 | 1.112 | 1.338 | 1.189 | 1.113 |
| CVXQP2_M__polish | 1.339 | 1.231 | 1.148 | 1.335 | 1.241 | 1.152 |
| CVXQP3_M__defaults | 1.372 | 1.132 | 1.116 | 1.365 | 1.150 | 1.117 |
| CVXQP3_M__tolerances | 1.369 | 1.104 | 1.117 | 1.364 | 1.125 | 1.121 |
| CVXQP3_M__polish | 1.363 | 1.149 | 1.176 | 1.365 | 1.167 | 1.174 |
| DPKLO1__polish | 1.304 | 1.175 | 1.088 | 1.316 | 1.215 | 1.084 |
| DUAL2__polish | 1.120 | 1.471 | 1.255 | 1.137 | 1.487 | 1.248 |
| DUAL3__polish | 1.033 | 1.447 | 1.311 | 1.044 | 1.457 | 1.312 |
| DUALC1__defaults | 1.281 | 1.264 | 1.128 | 1.339 | 1.382 | 1.123 |
| DUALC1__tolerances | 1.324 | 1.268 | 1.115 | 1.360 | 1.390 | 1.124 |
| DUALC1__polish | 1.321 | 1.255 | 1.114 | 1.378 | 1.387 | 1.107 |
| DUALC2__defaults | 1.286 | 1.279 | 1.056 | 1.328 | 1.408 | 1.087 |
| DUALC2__tolerances | 1.306 | 1.281 | 1.101 | 1.361 | 1.409 | 1.094 |
| DUALC2__polish | 1.320 | 1.279 | 1.062 | 1.360 | 1.409 | 1.048 |
| DUALC8__defaults | 1.278 | 1.200 | 1.131 | 1.345 | 1.344 | 1.147 |
| DUALC8__tolerances | 1.290 | 1.203 | 1.155 | 1.355 | 1.339 | 1.160 |
| DUALC8__polish | 1.290 | 1.217 | 1.140 | 1.352 | 1.358 | 1.136 |
| GOULDQP2__defaults | 1.176 | 0.863 | 1.099 | 1.248 | 0.924 | 1.110 |
| GOULDQP2__tolerances | 1.193 | 1.027 | 1.101 | 1.270 | 1.139 | 1.108 |
| GOULDQP2__polish | 1.189 | 1.029 | 1.113 | 1.275 | 1.087 | 1.111 |
| GOULDQP3__defaults | 1.231 | 0.998 | 1.132 | 1.287 | 1.176 | 1.151 |
| GOULDQP3__tolerances | 1.246 | 1.220 | 1.158 | 1.285 | 1.201 | 1.156 |
| GOULDQP3__polish | 1.224 | 1.202 | 1.138 | 1.281 | 1.365 | 1.131 |
| KSIP__defaults | 1.226 | 1.168 | 1.420 | 1.243 | 1.238 | 1.406 |
| KSIP__tolerances | 1.225 | 1.176 | 1.414 | 1.252 | 1.246 | 1.411 |
| KSIP__polish | 1.230 | 1.213 | 1.416 | 1.247 | 1.281 | 1.419 |
| LASER__defaults | 1.222 | 1.310 | 1.202 | 1.292 | 1.447 | 1.187 |
| LASER__tolerances | 1.213 | 1.307 | 1.191 | 1.298 | 1.448 | 1.196 |
| LASER__polish | 1.205 | 1.364 | 1.236 | 1.271 | 1.471 | 1.248 |
| MOSARQP1__defaults | 1.244 | 1.153 | 1.246 | 1.292 | 1.231 | 1.233 |
| MOSARQP1__tolerances | 1.258 | 1.146 | 1.228 | 1.316 | 1.228 | 1.240 |
| MOSARQP1__polish | 1.248 | 1.171 | 1.210 | 1.301 | 1.244 | 1.204 |
| MOSARQP2__defaults | 1.261 | 1.127 | 1.121 | 1.301 | 1.183 | 1.110 |
| MOSARQP2__tolerances | 1.259 | 1.134 | 1.128 | 1.291 | 1.185 | 1.126 |
| MOSARQP2__polish | 1.264 | 1.146 | 1.131 | 1.300 | 1.205 | 1.127 |
| PRIMAL1__tolerances | 1.162 | 1.086 | 1.165 | 1.152 | 1.120 | 1.173 |
| PRIMAL1__polish | 1.158 | 1.356 | 1.289 | 1.147 | 1.368 | 1.296 |
| PRIMAL2__defaults | 1.167 | 1.084 | 1.217 | 1.164 | 1.139 | 1.229 |
| PRIMAL2__tolerances | 1.181 | 1.089 | 1.227 | 1.180 | 1.150 | 1.216 |
| PRIMAL2__polish | 1.169 | 1.388 | 1.365 | 1.161 | 1.394 | 1.373 |
| PRIMAL3__defaults | 1.244 | 1.087 | 1.357 | 1.231 | 1.123 | 1.359 |
| PRIMAL3__tolerances | 1.245 | 1.082 | 1.362 | 1.233 | 1.116 | 1.349 |
| PRIMAL3__polish | 1.248 | 1.429 | 1.560 | 1.233 | 1.412 | 1.570 |
| PRIMAL4__defaults | 1.232 | 1.094 | 1.346 | 1.221 | 1.150 | 1.337 |
| PRIMAL4__tolerances | 1.228 | 1.079 | 1.351 | 1.216 | 1.128 | 1.334 |
| PRIMAL4__polish | 1.229 | 1.320 | 1.454 | 1.216 | 1.326 | 1.460 |
| PRIMALC1__defaults | 1.305 | 1.249 | 1.102 | 1.336 | 1.348 | 1.116 |
| PRIMALC1__tolerances | 1.302 | 1.252 | 1.109 | 1.345 | 1.338 | 1.098 |
| PRIMALC1__polish | 1.318 | 1.241 | 1.078 | 1.341 | 1.345 | 1.085 |
| PRIMALC2__defaults | 1.312 | 1.244 | 1.067 | 1.356 | 1.368 | 1.052 |
| PRIMALC2__tolerances | 1.322 | 1.249 | 1.108 | 1.375 | 1.360 | 1.094 |
| PRIMALC2__polish | 1.310 | 1.248 | 1.054 | 1.355 | 1.371 | 1.052 |
| PRIMALC5__defaults | 1.332 | 1.284 | 1.104 | 1.393 | 1.373 | 1.109 |
| PRIMALC5__tolerances | 1.343 | 1.282 | 1.125 | 1.398 | 1.380 | 1.101 |
| PRIMALC5__polish | 1.346 | 1.280 | 1.079 | 1.395 | 1.374 | 1.087 |
| PRIMALC8__defaults | 1.258 | 1.401 | 1.185 | 1.315 | 1.505 | 1.174 |
| PRIMALC8__tolerances | 1.251 | 1.401 | 1.191 | 1.304 | 1.501 | 1.180 |
| PRIMALC8__polish | 1.261 | 1.405 | 1.157 | 1.298 | 1.511 | 1.145 |
| Q25FV47__defaults | 1.263 | 1.076 | 1.522 | 1.273 | 1.095 | 1.522 |
| Q25FV47__tolerances | 1.266 | 1.074 | 1.523 | 1.277 | 1.094 | 1.522 |
| Q25FV47__polish | 1.264 | 1.089 | 1.729 | 1.273 | 1.107 | 1.730 |
| QADLITTL__defaults | 1.172 | 1.267 | 1.094 | 1.277 | 1.463 | 1.077 |
| QADLITTL__tolerances | 1.190 | 1.272 | 1.079 | 1.318 | 1.485 | 1.100 |
| QADLITTL__polish | 1.159 | 1.284 | 1.040 | 1.306 | 1.490 | 1.066 |
| QBANDM__defaults | 1.115 | 1.234 | 1.147 | 1.162 | 1.352 | 1.138 |
| QBANDM__tolerances | 1.116 | 1.236 | 1.146 | 1.148 | 1.354 | 1.157 |
| QBANDM__polish | 1.112 | 1.245 | 1.146 | 1.180 | 1.358 | 1.143 |
| QBEACONF__defaults | 1.284 | 1.177 | 1.096 | 1.327 | 1.254 | 1.090 |
| QBEACONF__tolerances | 1.269 | 1.150 | 1.115 | 1.319 | 1.241 | 1.096 |
| QBEACONF__polish | 1.288 | 1.221 | 1.193 | 1.328 | 1.301 | 1.184 |
| QBORE3D__defaults | 1.149 | 1.148 | 1.088 | 1.239 | 1.367 | 1.073 |
| QBORE3D__tolerances | 1.141 | 1.147 | 1.055 | 1.247 | 1.365 | 1.076 |
| QBORE3D__polish | 1.145 | 1.156 | 1.063 | 1.237 | 1.371 | 1.057 |
| QBRANDY__defaults | 1.235 | 1.178 | 1.133 | 1.272 | 1.283 | 1.132 |
| QBRANDY__tolerances | 1.240 | 1.191 | 1.102 | 1.270 | 1.286 | 1.110 |
| QBRANDY__polish | 1.234 | 1.195 | 1.112 | 1.269 | 1.276 | 1.114 |
| QCAPRI__defaults | 1.271 | 1.266 | 1.102 | 1.318 | 1.377 | 1.117 |
| QCAPRI__tolerances | 1.270 | 1.262 | 1.104 | 1.309 | 1.367 | 1.116 |
| QCAPRI__polish | 1.255 | 1.262 | 1.087 | 1.304 | 1.368 | 1.079 |
| QE226__defaults | 1.236 | 1.166 | 1.144 | 1.275 | 1.249 | 1.127 |
| QE226__tolerances | 1.253 | 1.170 | 1.137 | 1.270 | 1.252 | 1.139 |
| QE226__polish | 1.240 | 1.184 | 1.166 | 1.273 | 1.266 | 1.164 |
| QETAMACR__defaults | 1.355 | 1.117 | 1.173 | 1.362 | 1.142 | 1.176 |
| QETAMACR__tolerances | 1.361 | 1.113 | 1.173 | 1.360 | 1.138 | 1.181 |
| QETAMACR__polish | 1.353 | 1.123 | 1.185 | 1.363 | 1.147 | 1.185 |
| QFFFFF80__defaults | 1.292 | 1.166 | 1.235 | 1.330 | 1.215 | 1.230 |
| QFFFFF80__tolerances | 1.284 | 1.165 | 1.252 | 1.331 | 1.213 | 1.254 |
| QFFFFF80__polish | 1.297 | 1.167 | 1.222 | 1.338 | 1.216 | 1.223 |
| QFORPLAN__defaults | 1.320 | 1.190 | 1.232 | 1.337 | 1.260 | 1.217 |
| QFORPLAN__tolerances | 1.328 | 1.187 | 1.222 | 1.347 | 1.258 | 1.223 |
| QFORPLAN__polish | 1.327 | 1.260 | 1.242 | 1.342 | 1.315 | 1.244 |
| QGFRDXPN__defaults | 1.176 | 1.335 | 1.151 | 1.233 | 1.505 | 1.162 |
| QGFRDXPN__tolerances | 1.169 | 1.337 | 1.154 | 1.253 | 1.513 | 1.146 |
| QGFRDXPN__polish | 1.163 | 1.335 | 1.139 | 1.245 | 1.506 | 1.139 |
| QGROW15__defaults | 1.214 | 1.217 | 1.202 | 1.313 | 1.326 | 1.193 |
| QGROW15__tolerances | 1.217 | 1.241 | 1.223 | 1.314 | 1.315 | 1.204 |
| QGROW15__polish | 1.204 | 1.213 | 1.298 | 1.303 | 1.333 | 1.294 |
| QGROW22__defaults | 1.183 | 1.273 | 1.261 | 1.275 | 1.333 | 1.261 |
| QGROW22__tolerances | 1.184 | 1.270 | 1.263 | 1.268 | 1.332 | 1.270 |
| QGROW22__polish | 1.174 | 1.283 | 1.335 | 1.262 | 1.344 | 1.330 |
| QGROW7__defaults | 1.196 | 1.267 | 1.138 | 1.289 | 1.356 | 1.142 |
| QGROW7__tolerances | 1.199 | 1.247 | 1.130 | 1.292 | 1.354 | 1.137 |
| QGROW7__polish | 1.202 | 1.272 | 1.195 | 1.290 | 1.352 | 1.187 |
| QISRAEL__defaults | 1.293 | 1.183 | 1.113 | 1.319 | 1.276 | 1.100 |
| QISRAEL__tolerances | 1.306 | 1.188 | 1.100 | 1.331 | 1.285 | 1.094 |
| QISRAEL__polish | 1.285 | 1.194 | 1.132 | 1.323 | 1.288 | 1.130 |
| QPCBLEND__tolerances | 1.235 | 1.085 | 1.103 | 1.272 | 1.180 | 1.096 |
| QPCBOEI1__defaults | 1.258 | 1.189 | 1.135 | 1.294 | 1.273 | 1.145 |
| QPCBOEI1__tolerances | 1.260 | 1.193 | 1.135 | 1.287 | 1.275 | 1.137 |
| QPCBOEI1__polish | 1.254 | 1.183 | 1.158 | 1.283 | 1.277 | 1.162 |
| QPCBOEI2__defaults | 1.246 | 1.265 | 1.112 | 1.292 | 1.395 | 1.110 |
| QPCBOEI2__tolerances | 1.233 | 1.263 | 1.107 | 1.286 | 1.395 | 1.106 |
| QPCBOEI2__polish | 1.224 | 1.263 | 1.042 | 1.278 | 1.380 | 1.042 |
| QPCSTAIR__defaults | 1.175 | 1.199 | 1.181 | 1.248 | 1.272 | 1.170 |
| QPCSTAIR__tolerances | 1.182 | 1.197 | 1.172 | 1.245 | 1.270 | 1.192 |
| QPCSTAIR__polish | 1.176 | 1.202 | 1.190 | 1.250 | 1.271 | 1.181 |
| QPILOTNO__defaults | 1.232 | 1.121 | 1.265 | 1.235 | 1.160 | 1.265 |
| QPILOTNO__tolerances | 1.229 | 1.119 | 1.271 | 1.241 | 1.157 | 1.272 |
| QPILOTNO__polish | 1.222 | 1.126 | 1.267 | 1.222 | 1.165 | 1.265 |
| QRECIPE__tolerances | 1.253 | 1.160 | 1.072 | 1.323 | 1.322 | 1.077 |
| QSC205__defaults | 1.169 | 1.362 | 1.059 | 1.252 | 1.549 | 1.078 |
| QSC205__tolerances | 1.196 | 1.354 | 1.073 | 1.255 | 1.552 | 1.076 |
| QSC205__polish | 1.188 | 1.373 | 1.046 | 1.244 | 1.530 | 1.050 |
| QSCAGR25__defaults | 1.214 | 1.350 | 1.095 | 1.279 | 1.545 | 1.114 |
| QSCAGR25__tolerances | 1.205 | 1.357 | 1.104 | 1.281 | 1.541 | 1.100 |
| QSCAGR25__polish | 1.216 | 1.362 | 1.116 | 1.278 | 1.541 | 1.118 |
| QSCAGR7__defaults | 1.208 | 1.138 | 1.048 | 1.239 | 1.438 | 1.051 |
| QSCAGR7__tolerances | 1.173 | 1.283 | 1.023 | 1.243 | 1.528 | 1.013 |
| QSCAGR7__polish | 1.190 | 1.198 | 1.052 | 1.251 | 1.486 | 1.040 |
| QSCFXM1__defaults | 1.178 | 1.247 | 1.122 | 1.211 | 1.345 | 1.132 |
| QSCFXM1__tolerances | 1.178 | 1.248 | 1.154 | 1.211 | 1.348 | 1.134 |
| QSCFXM1__polish | 1.188 | 1.254 | 1.115 | 1.221 | 1.357 | 1.120 |
| QSCFXM2__defaults | 1.168 | 1.187 | 1.195 | 1.185 | 1.266 | 1.193 |
| QSCFXM2__tolerances | 1.160 | 1.183 | 1.201 | 1.178 | 1.262 | 1.193 |
| QSCFXM2__polish | 1.164 | 1.187 | 1.179 | 1.187 | 1.264 | 1.170 |
| QSCFXM3__defaults | 1.169 | 1.185 | 1.220 | 1.193 | 1.256 | 1.225 |
| QSCFXM3__tolerances | 1.166 | 1.187 | 1.224 | 1.201 | 1.256 | 1.222 |
| QSCFXM3__polish | 1.166 | 1.186 | 1.209 | 1.189 | 1.256 | 1.203 |
| QSCORPIO__defaults | 1.146 | 1.283 | 1.094 | 1.247 | 1.463 | 1.107 |
| QSCORPIO__tolerances | 1.144 | 1.288 | 1.117 | 1.249 | 1.480 | 1.096 |
| QSCORPIO__polish | 1.147 | 1.247 | 1.090 | 1.245 | 1.433 | 1.070 |
| QSCRS8__defaults | 1.194 | 1.334 | 1.163 | 1.270 | 1.452 | 1.170 |
| QSCRS8__tolerances | 1.193 | 1.334 | 1.165 | 1.279 | 1.447 | 1.155 |
| QSCRS8__polish | 1.182 | 1.338 | 1.151 | 1.264 | 1.460 | 1.143 |
| QSCSD1__defaults | 1.238 | 1.385 | 1.134 | 1.297 | 1.526 | 1.138 |
| QSCSD1__tolerances | 1.241 | 1.329 | 1.119 | 1.297 | 1.532 | 1.144 |
| QSCSD1__polish | 1.244 | 1.385 | 1.173 | 1.301 | 1.522 | 1.171 |
| QSCSD6__defaults | 1.272 | 1.405 | 1.215 | 1.325 | 1.528 | 1.216 |
| QSCSD6__tolerances | 1.269 | 1.408 | 1.204 | 1.336 | 1.525 | 1.197 |
| QSCSD6__polish | 1.263 | 1.409 | 1.263 | 1.314 | 1.519 | 1.259 |
| QSCSD8__defaults | 1.247 | 1.446 | 1.266 | 1.312 | 1.548 | 1.264 |
| QSCSD8__tolerances | 1.251 | 1.442 | 1.265 | 1.300 | 1.546 | 1.279 |
| QSCSD8__polish | 1.242 | 1.432 | 1.324 | 1.300 | 1.540 | 1.327 |
| QSCTAP1__defaults | 1.224 | 1.378 | 1.121 | 1.291 | 1.549 | 1.115 |
| QSCTAP1__tolerances | 1.243 | 1.385 | 1.095 | 1.293 | 1.547 | 1.109 |
| QSCTAP1__polish | 1.253 | 1.377 | 1.076 | 1.309 | 1.551 | 1.079 |
| QSCTAP2__defaults | 1.245 | 1.356 | 1.203 | 1.294 | 1.446 | 1.201 |
| QSCTAP2__tolerances | 1.251 | 1.355 | 1.209 | 1.305 | 1.446 | 1.196 |
| QSCTAP2__polish | 1.251 | 1.356 | 1.269 | 1.298 | 1.443 | 1.268 |
| QSCTAP3__defaults | 1.219 | 1.350 | 1.220 | 1.265 | 1.437 | 1.216 |
| QSCTAP3__tolerances | 1.223 | 1.355 | 1.236 | 1.270 | 1.439 | 1.240 |
| QSCTAP3__polish | 1.214 | 1.352 | 1.279 | 1.264 | 1.430 | 1.277 |
| QSEBA__defaults | 1.262 | 1.122 | 1.152 | 1.314 | 1.248 | 1.146 |
| QSEBA__tolerances | 1.255 | 1.121 | 1.145 | 1.333 | 1.258 | 1.152 |
| QSEBA__polish | 1.257 | 1.122 | 1.141 | 1.333 | 1.255 | 1.135 |
| QSHARE1B__defaults | 1.233 | 1.220 | 1.088 | 1.284 | 1.356 | 1.074 |
| QSHARE1B__tolerances | 1.238 | 1.193 | 1.074 | 1.273 | 1.296 | 1.081 |
| QSHARE1B__polish | 1.235 | 1.194 | 1.082 | 1.290 | 1.367 | 1.068 |
| QSHARE2B__defaults | 1.207 | 1.203 | 1.025 | 1.237 | 1.334 | 1.007 |
| QSHARE2B__tolerances | 1.223 | 1.195 | 1.033 | 1.257 | 1.329 | 1.022 |
| QSHARE2B__polish | 1.220 | 1.202 | 1.006 | 1.261 | 1.328 | 1.004 |
| QSHELL__defaults | 1.224 | 1.223 | 1.457 | 1.242 | 1.227 | 1.462 |
| QSHELL__tolerances | 1.225 | 1.115 | 1.463 | 1.248 | 1.162 | 1.459 |
| QSHELL__polish | 1.222 | 1.328 | 1.611 | 1.241 | 1.346 | 1.615 |
| QSHIP04L__defaults | 1.274 | 1.462 | 1.204 | 1.333 | 1.592 | 1.207 |
| QSHIP04L__tolerances | 1.291 | 1.474 | 1.209 | 1.352 | 1.623 | 1.197 |
| QSHIP04L__polish | 1.279 | 1.450 | 1.220 | 1.344 | 1.552 | 1.218 |
| QSHIP04S__defaults | 1.254 | 1.372 | 1.174 | 1.319 | 1.517 | 1.192 |
| QSHIP04S__tolerances | 1.251 | 1.337 | 1.198 | 1.317 | 1.477 | 1.199 |
| QSHIP04S__polish | 1.251 | 1.391 | 1.216 | 1.321 | 1.504 | 1.226 |
| QSHIP08L__defaults | 1.325 | 1.261 | 1.427 | 1.342 | 1.271 | 1.428 |
| QSHIP08L__tolerances | 1.327 | 1.172 | 1.423 | 1.343 | 1.204 | 1.428 |
| QSHIP08L__polish | 1.324 | 1.319 | 1.397 | 1.338 | 1.329 | 1.399 |
| QSHIP08S__defaults | 1.252 | 1.260 | 1.315 | 1.296 | 1.315 | 1.327 |
| QSHIP08S__tolerances | 1.254 | 1.239 | 1.323 | 1.291 | 1.291 | 1.334 |
| QSHIP08S__polish | 1.241 | 1.311 | 1.427 | 1.289 | 1.354 | 1.427 |
| QSHIP12L__defaults | 1.354 | 1.163 | 1.448 | 1.366 | 1.182 | 1.446 |
| QSHIP12L__tolerances | 1.354 | 1.143 | 1.447 | 1.365 | 1.163 | 1.451 |
| QSHIP12L__polish | 1.353 | 1.192 | 1.435 | 1.364 | 1.208 | 1.432 |
| QSHIP12S__defaults | 1.203 | 1.214 | 1.361 | 1.248 | 1.265 | 1.359 |
| QSHIP12S__tolerances | 1.207 | 1.202 | 1.362 | 1.266 | 1.254 | 1.367 |
| QSHIP12S__polish | 1.200 | 1.234 | 1.426 | 1.255 | 1.276 | 1.422 |
| QSIERRA__defaults | 1.224 | 1.425 | 1.209 | 1.281 | 1.525 | 1.193 |
| QSIERRA__tolerances | 1.225 | 1.396 | 1.204 | 1.277 | 1.495 | 1.198 |
| QSIERRA__polish | 1.217 | 1.415 | 1.182 | 1.283 | 1.518 | 1.178 |
| QSTAIR__defaults | 1.195 | 1.154 | 1.226 | 1.250 | 1.235 | 1.213 |
| QSTAIR__tolerances | 1.206 | 1.163 | 1.209 | 1.258 | 1.243 | 1.209 |
| QSTAIR__polish | 1.205 | 1.150 | 1.197 | 1.261 | 1.252 | 1.193 |
| QSTANDAT__defaults | 1.225 | 1.412 | 1.171 | 1.306 | 1.540 | 1.170 |
| QSTANDAT__tolerances | 1.209 | 1.407 | 1.178 | 1.281 | 1.542 | 1.172 |
| QSTANDAT__polish | 1.224 | 1.425 | 1.161 | 1.286 | 1.546 | 1.161 |
| STADAT1__defaults | 1.180 | 1.199 | 1.308 | 1.264 | 1.296 | 1.292 |
| STADAT1__tolerances | 1.166 | 1.197 | 1.286 | 1.276 | 1.292 | 1.283 |
| STADAT1__polish | 1.184 | 1.196 | 1.281 | 1.271 | 1.290 | 1.279 |
| STADAT2__defaults | 1.174 | 1.200 | 1.285 | 1.269 | 1.285 | 1.295 |
| STADAT2__tolerances | 1.191 | 1.198 | 1.288 | 1.254 | 1.294 | 1.299 |
| STADAT2__polish | 1.175 | 1.195 | 1.281 | 1.265 | 1.293 | 1.275 |
| STCQP1__defaults | 1.315 | 1.112 | 1.372 | 1.341 | 1.162 | 1.365 |
| STCQP1__tolerances | 1.317 | 1.218 | 1.416 | 1.346 | 1.254 | 1.411 |
| STCQP1__polish | 1.315 | 1.316 | 1.494 | 1.344 | 1.340 | 1.493 |
| STCQP2__defaults | 1.366 | 1.082 | 1.320 | 1.378 | 1.111 | 1.319 |
| STCQP2__tolerances | 1.364 | 1.236 | 1.341 | 1.376 | 1.252 | 1.346 |
| STCQP2__polish | 1.367 | 1.282 | 1.350 | 1.380 | 1.294 | 1.350 |
| VALUES__defaults | 1.283 | 1.170 | 1.143 | 1.321 | 1.234 | 1.163 |
| VALUES__tolerances | 1.278 | 1.141 | 1.177 | 1.329 | 1.211 | 1.174 |
| YAO__defaults | 1.200 | 1.126 | 1.196 | 1.292 | 1.201 | 1.208 |
| YAO__tolerances | 1.215 | 1.103 | 1.201 | 1.283 | 1.209 | 1.205 |
| YAO__polish | 1.193 | 1.105 | 1.182 | 1.273 | 1.207 | 1.177 |
| equality_n1000 | 1.485 | 1.044 | 1.087 | 1.476 | 1.050 | 1.087 |
| equality_n10000 | 1.206 | 1.014 | 1.060 | 1.209 | 1.016 | 1.060 |
| equality_n3000 | 1.215 | 1.008 | 1.101 | 1.212 | 1.007 | 1.100 |
| qp_n1000 | 1.483 | 1.357 | 1.086 | 1.476 | 1.353 | 1.082 |
| qp_n10000 | 1.220 | 1.023 | 1.059 | 1.221 | 1.024 | 1.060 |
| qp_n3000 | 1.212 | 1.010 | 1.103 | 1.211 | 1.009 | 1.101 |

## Follow-up

These pairs are above the solve limit of 2.0 or the memory limit of 1.5.

- PRIMAL3__polish: memory over c_o2 is 1.560.
- PRIMAL3__polish: memory over c_o3 is 1.570.
- Q25FV47__defaults: memory over c_o2 is 1.522.
- Q25FV47__defaults: memory over c_o3 is 1.522.
- Q25FV47__tolerances: memory over c_o2 is 1.523.
- Q25FV47__tolerances: memory over c_o3 is 1.522.
- Q25FV47__polish: memory over c_o2 is 1.729.
- Q25FV47__polish: memory over c_o3 is 1.730.
- QSHELL__polish: memory over c_o2 is 1.611.
- QSHELL__polish: memory over c_o3 is 1.615.

## Too short to time

74 pairs are too short to time.
39 of them have a recorded whole-driver time under 1 ms and were not run again.
35 of them are under the solve floor on this driver, or the first median solve was under 2 ms and the second run moved by more than 10 percent.

## Parity

No timed candidate disagreed on the iteration count or on the hash of x.

These pairs stopped before a complete sample.

- VALUES__polish: rust Error: Data(PolishLinearSystem { code: 4, source: Nonconvex { code: -2, positive_pivots: 198 } }) Command exited with non-zero status 1 3704

## Second run

These pairs moved by more than 10 percent. Both values are the ratio from that run.

- GOULDQP3__defaults: absent from the second run.

## Generated problems

Six random problems use the same construction as the saved cases, at 1 percent sampling.
The case reader accepts at most 10000 constraints, so the constraint count is `min(n + n // 2, 10000)`.

- equality_n1000: `d8b7184e37b4b7811dd7775b4f4f19b49c0b7a381383827d4d0fda799b649a48`
- equality_n10000: `6610625a5b76c740a6b671f6f405e2f7fbe6b8eb6e61eb36f46b5b5211504a77`
- equality_n3000: `9bb2a1f10d03aaba3a66d4b865f019b564ad9e8aee3dfe43f4f7f567e917d8e2`
- qp_n1000: `3caf51978c8759d9f94cc3bd78115cfc9302505a700e9feacd74604fb64e2d7b`
- qp_n10000: `7be98f98aa7778d690dfb172d782798595cb900550cadec278275c4b493439f7`
- qp_n3000: `4740719be5fca09583bcccf5395481908fed125735876bf884f4704e072fb04d`

## What the numbers do not show

- Other machines.
- Other compiler settings, other linear solvers, or a different tolerance.
- A run with more than one thread.
- Solver memory alone. The Rust peak includes the case reader.
