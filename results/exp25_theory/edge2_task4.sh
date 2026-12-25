#!/bin/zsh
# Fourth task (25 December 2026): the checks that were not run, the comparison with matrix 2400, and cut-off 30.
# Run from the project root, one part at a time:   zsh results/exp25_theory/edge2_task4.sh PART
#   PART = cut20 | cut13 | cut8 | cut5 | range20 | range13 | range8 | held20 | held13 | held8 | small | coeffs | c30smooth | c30 | c30tests
# Every job: the memory check must print OK first; the job is watched twice a second and STOPPED if it grows past 920 MB (950 MB before 07:25);
# one job at a time.  A line per job (exit code, largest memory, seconds) is added to results/exp25_theory/edge2_task4_runs.log.
# Only stored states and stored zeta zeros are read; no eigenvalue run is made.
cd . || exit 1
E=results/exp25_theory
LOGDIR=${E2_LOGDIR:-/private/tmp/claude-501/s/478534708405/scratchpad}
RUNLOG=$E/edge2_task4_runs.log
T=results/exp24/theory_helper
M5=$T/extraN_c5_N1920.json; M8=$T/extraN_c8_N1920.json; M13=$T/extraN_c13_N1920.json; M20=results/exp25/runs/c20_N1920.json
M30=results/exp25/runs/c30_N1920.json; S30=results/exp25/runs/c30_N560.json,results/exp25/runs/c30_N960.json,results/exp25/runs/c30_N1440.json
C30=(E2_TMAX=22619.47 E2_NOGRID=1 E2_SKIP_O=1)
PY=./.venv/bin/python
guard() {   # guard name command ...
  local name=$1; shift
  # SZ = size of the job in GB that is announced to the memory check (1 unless a part sets it lower for a job known to be small);
  # the watch stops the job at 0.92 of that size.  E2_WAIT = seconds to wait for the memory check to say OK (default: do not wait).
  local sz=${SZ:-1} waited=0
  while ! /usr/bin/python3 tools/memcheck.py $sz; do
    if (( waited >= ${E2_WAIT:-0} )); then echo "$(date +%H:%M:%S) $name: memory check said NO (job size $sz GB), not started" | tee -a $RUNLOG; return 1; fi
    sleep 10; waited=$(( waited + 10 ))
  done
  local thr=$(printf "%.0f" $(( sz * 920000 )))
  local t0=$(date +%s)
  "$@" > $LOGDIR/$name.log 2>&1 &
  local pid=$! peak=0 rss killed=""
  while kill -0 $pid 2>/dev/null; do
    rss=$(ps -o rss= -p $pid 2>/dev/null | tr -d ' ')
    if [[ -n $rss ]]; then
      (( rss > peak )) && peak=$rss
      if (( rss > thr )); then kill $pid; killed=" STOPPED BY THE WATCH (above $(( thr / 1000 )) MB)"; fi
    fi
    sleep 0.5
  done
  wait $pid; local ec=$?
  echo "$(date +%H:%M:%S) $name: exit $ec, largest memory $(( peak / 1000 )) MB, $(( $(date +%s) - t0 )) s$killed" | tee -a $RUNLOG
  return $ec
}
fam() {     # fam c J tag state VAR=value ...
  local c=$1 J=$2 tag=$3 st=$4; shift 4
  guard edge2_run_c${c}${tag} env E2_JMAX=$J E2_TAG=$tag E2_MU=0.03 E2_MEMLIMIT_MB=$(printf "%.0f" $(( ${SZ:-1} * 900 ))) "$@" PYTHONPATH=src $PY $E/edge2_family.py $c $st
}
case $1 in
  # 1a. the list of zeros cut at X times R (the centres of the new members then stop at 0.3 X R, as in the first test with X = 20)
  cut20) for X in 10 30 40 50; do fam 20 45 _x$X $M20 E2_XCUT=$X || break; done ;;
  cut13) for X in 10 20 30 40 50; do fam 13 31 _x$X $M13 E2_XCUT=$X || break; done ;;
  cut8)  for X in 10 20 30 40 50; do fam 8 19 _x$X $M8 E2_XCUT=$X || break; done ;;
  cut5)  for X in 10 20 30 40 50; do fam 5 13 _x$X $M5 E2_XCUT=$X || break; done ;;
  # 1b. all zeros up to 60 R, but the centres of the new members stop at S times R (prime powers only at c = 20, to save memory)
  range20) for S in 3 6 9 12 18 24 30; do fam 20 45 _s$S $M20 E2_SMAXX=$S E2_SKIP_O=1 || break; done ;;
  range13) for S in 3 6 9 12 24 30; do fam 13 31 _s$S $M13 E2_SMAXX=$S || break; done ;;
  range8)  for S in 3 6 9 12 24 30; do fam 8 19 _s$S $M8 E2_SMAXX=$S || break; done ;;
  # 1b2. the same member range (centres up to S R), but the list of zeros cut at X R: for a fixed set of members the value must not depend on X if the tail rule is right
  cutrange20) for S in 6 12; do for X in 20 30 40 50; do fam 20 45 _s${S}x$X $M20 E2_SMAXX=$S E2_XCUT=$X E2_SKIP_O=1 || break 2; done; done ;;
  cutrange13) for S in 6 12; do for X in 20 30 40 50; do fam 13 31 _s${S}x$X $M13 E2_SMAXX=$S E2_XCUT=$X || break 2; done; done ;;
  cutrange8)  for S in 6 12; do for X in 20 30 40 50; do fam 8 19 _s${S}x$X $M8 E2_SMAXX=$S E2_XCUT=$X || break 2; done; done ;;
  range5) for S in 3 6 9 12 24 30; do fam 5 13 _s$S $M5 E2_SMAXX=$S || break; done ;;
  cutrange5) for S in 6 12; do for X in 20 30 40 50; do fam 5 13 _s${S}x$X $M5 E2_SMAXX=$S E2_XCUT=$X || break 2; done; done ;;
  full20) fam 20 45 _s12full $M20 E2_SMAXX=12 || exit 1; fam 20 45 _s6full $M20 E2_SMAXX=6 ;;
  # 1c. the held-out test: minimise with the zeros below X R, count the energy with all zeros up to 60 R
  held20) for X in 10 20 30 40; do fam 20 45 _h$X $M20 E2_XSOLVE=$X E2_SKIP_O=1 || break; done ;;
  held13) for X in 10 20 30 40; do fam 13 31 _h$X $M13 E2_XSOLVE=$X || break; done ;;
  held8)  for X in 10 20 30 40; do fam 8 19 _h$X $M8 E2_XSOLVE=$X || break; done ;;
  # 1d. the two small scripts
  small) guard edge2_lastzero_runs env PYTHONPATH=src $PY $E/edge2_lastzero_runs.py
         guard edge2_shape_model env PYTHONPATH=src $PY $E/edge2_shape_model.py ;;
  # 2. the family state against the matrix states, coefficient by coefficient
  coeffs) guard edge2_coeffs_c20 env PYTHONPATH=src $PY $E/edge2_coeffs.py 20 45 2400 $T/extraN_c20_N960.json $M20 results/exp25/runs/c20_N2400.json
          guard edge2_coeffs_c13 env PYTHONPATH=src $PY $E/edge2_coeffs.py 13 31 1320 $T/extraN_c13_N960.json results/exp25/runs/c13_N1440.json $M13
          guard edge2_coeffs_c8 env PYTHONPATH=src $PY $E/edge2_coeffs.py 8 19 660 $T/extraN_c8_N960.json $M8
          guard edge2_coeffs_c5 env PYTHONPATH=src $PY $E/edge2_coeffs.py 5 13 320 $M5 ;;
  # 2b. the same for the family with centres up to 12 R only (the run that does not gain from the tail rule)
  coeffs12) guard edge2_coeffs_c20_s12full env E2_TAG=_s12full E2_SMAXX=12 PYTHONPATH=src $PY $E/edge2_coeffs.py 20 45 2400 $T/extraN_c20_N960.json $M20 results/exp25/runs/c20_N2400.json
            guard edge2_coeffs_c13_s12 env E2_TAG=_s12 E2_SMAXX=12 PYTHONPATH=src $PY $E/edge2_coeffs.py 13 31 1320 $T/extraN_c13_N960.json results/exp25/runs/c13_N1440.json $M13
            guard edge2_coeffs_c8_s12 env E2_TAG=_s12 E2_SMAXX=12 PYTHONPATH=src $PY $E/edge2_coeffs.py 8 19 660 $T/extraN_c8_N960.json $M8
            guard edge2_coeffs_c5_s12 env E2_TAG=_s12 E2_SMAXX=12 PYTHONPATH=src $PY $E/edge2_coeffs.py 5 13 320 $M5 ;;
  # 3. cut-off 30.  Smooth members up to psi_132 (65 members).  First the zeros up to 40 R, then the file is extended to 60 R.
  #    Members at prime powers only (E2_SKIP_O), or the coarse set of centres, to stay below 1 GB.  Centres up to 12 R (see the report).
  c30a) fam 30 65 _T40s12 $M30 E2_TMAX=15079.64 E2_NOGRID=1 E2_SKIP_O=1 E2_SMAXX=12 E2_STATES=$S30 ;;
  # c30a reached 945 MB (4830 columns): too near the limit.  From here on the side centres are 1.5 rad apart (about 3400 columns) or wider.
  c30b) fam 30 65 _s12 $M30 ${C30[@]} E2_SMAXX=12 E2_DPHI_SIDE=1.5 E2_MU=0.3,0.1,0.03,0.01,0.003 E2_STATES=$S30 ;;
  c30c) fam 30 65 _s12x40 $M30 ${C30[@]} E2_SMAXX=12 E2_DPHI_SIDE=1.5 E2_XCUT=40 || exit 1
        fam 30 65 _s12x50 $M30 ${C30[@]} E2_SMAXX=12 E2_DPHI_SIDE=1.5 E2_XCUT=50 || exit 1
        fam 30 65 _s6 $M30 ${C30[@]} E2_SMAXX=6 E2_DPHI_SIDE=1.5 || exit 1
        fam 30 65 _s6x40 $M30 ${C30[@]} E2_SMAXX=6 E2_DPHI_SIDE=1.5 E2_XCUT=40 || exit 1
        fam 30 65 _s9 $M30 ${C30[@]} E2_SMAXX=9 E2_DPHI_SIDE=1.5 || exit 1
        fam 30 65 _ref $M30 ${C30[@]} E2_DPHI_SIDE=1.5 ;;
  c30d) fam 30 65 _s12side2 $M30 ${C30[@]} E2_SMAXX=12 E2_DPHI_SIDE=2.0 || exit 1
        fam 30 65 _s12side3P $M30 ${C30[@]} E2_SMAXX=12 E2_DPHI_SIDE=3.0 || exit 1
        fam 30 65 _s12side3 $M30 E2_TMAX=22619.47 E2_NOGRID=1 E2_SMAXX=12 E2_DPHI_SIDE=3.0 || exit 1
        for J in 35 45 55; do fam 30 $J _s12side2_J$J $M30 ${C30[@]} E2_SMAXX=12 E2_DPHI_SIDE=2.0 || break; done ;;
  # c30e: the same tests with fewer members per job (side centres 3 rad apart), because from 07:27 the memory check allowed only small jobs
  c30e) SZ=0.45
        fam 30 65 _s12side3P $M30 ${C30[@]} E2_SMAXX=12 E2_DPHI_SIDE=3.0 || exit 1
        for X in 40 50; do fam 30 65 _s12side3Px$X $M30 ${C30[@]} E2_SMAXX=12 E2_DPHI_SIDE=3.0 E2_XCUT=$X || exit 1; done
        for S in 6 9; do fam 30 65 _s${S}side3P $M30 ${C30[@]} E2_SMAXX=$S E2_DPHI_SIDE=3.0 || exit 1; done
        fam 30 65 _s6side3Px40 $M30 ${C30[@]} E2_SMAXX=6 E2_DPHI_SIDE=3.0 E2_XCUT=40 || exit 1
        fam 30 65 _refside3P $M30 ${C30[@]} E2_DPHI_SIDE=3.0 || exit 1
        for J in 35 45 55; do fam 30 $J _s12side3P_J$J $M30 ${C30[@]} E2_SMAXX=12 E2_DPHI_SIDE=3.0 || exit 1; done ;;
  c30f) SZ=0.6;  fam 30 65 _s12side2 $M30 ${C30[@]} E2_SMAXX=12 E2_DPHI_SIDE=2.0 || exit 1
        SZ=0.7;  fam 30 65 _s12side3 $M30 E2_TMAX=22619.47 E2_NOGRID=1 E2_SMAXX=12 E2_DPHI_SIDE=3.0 || exit 1
        SZ=0.82; fam 30 65 _s12x40 $M30 ${C30[@]} E2_SMAXX=12 E2_DPHI_SIDE=1.5 E2_XCUT=40 || exit 1
        SZ=0.82; fam 30 65 _s12x50 $M30 ${C30[@]} E2_SMAXX=12 E2_DPHI_SIDE=1.5 E2_XCUT=50 ;;
  c30g) fam 30 65 _s6x50 $M30 ${C30[@]} E2_SMAXX=6 E2_DPHI_SIDE=1.5 E2_XCUT=50 || exit 1
        fam 30 65 _h30side2 $M30 ${C30[@]} E2_DPHI_SIDE=2.0 E2_XSOLVE=30 ;;
  coeffs13b) SZ=0.15
 guard edge2_coeffs_c13_s12 env E2_TAG=_s12 E2_SMAXX=12 PYTHONPATH=src $PY $E/edge2_coeffs.py 13 31 1320 $T/extraN_c13_N960.json results/exp25/runs/c13_N1440.json $M13 results/exp25/runs/c13_N2400.json ;;
  *) echo "unknown part: $1"; exit 1 ;;
esac
