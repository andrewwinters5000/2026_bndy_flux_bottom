#!/usr/bin/env bash
# Run all simulations and regenerate all figures of the paper.
# Usage: ./run_all.sh            (from the `code` directory)
# Environment variables: THREADS_REF (default 10) and THREADS (default 4) Julia threads.
set -euo pipefail
cd "$(dirname "$0")"
THREADS_REF=${THREADS_REF:-10}
THREADS=${THREADS:-4}

julia --project=.        -e 'using Pkg; Pkg.instantiate()'
julia --project=plotting -e 'using Pkg; Pkg.instantiate()'

# ---------------- manufactured solution (each run takes less than a minute)
for v in novel hll llf hll_ec llf_ec; do
    julia --project=. scripts/run_mms.jl $v sub
    julia --project=. scripts/run_mms.jl $v super
done
# the crashing subcritical variants with a smaller time step (crash times are unchanged)
for v in hll_ec llf llf_ec; do
    CFL=0.1 julia --project=. scripts/run_mms.jl $v sub out/mms_sub_${v}_cfl0.1
done

# ---------------- geostrophic adjustment
# reference solution on [-40,40]^2 (about 16 min with 10 threads), started first in the background
julia -t $THREADS_REF --project=. scripts/run_geo.jl ref > out_geo_ref.log 2>&1 &
REF_PID=$!
# fixed time step dt = 0.01 runs on [-10,10]^2 (about 2 min each)
for v in outflow switch classic wall; do
    julia -t $THREADS --project=. scripts/run_geo.jl $v || echo "run_geo.jl $v failed (expected for classic)"
done
# CFL = 0.5 runs with diagnostics and energy history (several minutes each), lake at rest check
julia -t $THREADS --project=. scripts/run_geo_diagnostics.jl outflow 0.0 10.0
julia -t $THREADS --project=. scripts/run_lake_at_rest.jl
julia -t $THREADS --project=. scripts/run_geo_diagnostics.jl outflow
julia -t $THREADS --project=. scripts/run_geo_diagnostics.jl switch
wait $REF_PID
julia scripts/reflection.jl

# ---------------- split island, one thread per run (the reference takes about 5 min)
for v in ref novel hll wall rest rest_wall sealevel sealevel_noref \
         curved curved_hll rest_curved; do   # sealevel_noref stops early (expected)
    julia --project=. scripts/run_island.jl $v &
done
wait
julia scripts/island_error.jl

# ---------------- figures
julia --project=plotting plotting/plot_mms.jl
julia --project=plotting plotting/plot_geo.jl
julia --project=plotting plotting/plot_energy.jl
julia --project=plotting plotting/plot_island.jl
