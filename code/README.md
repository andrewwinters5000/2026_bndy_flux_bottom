# Numerical experiments

This directory contains all source code required to reproduce the numerical experiments presented
in the paper. Run all commands below from this directory (`code`) in a terminal.

## Setup

| Software | Version |
|---|---|
| Julia | 1.11.3 |
| Trixi.jl | 0.12.0 |
| TrixiShallowWater.jl | 0.2.0 |
| OrdinaryDiffEqLowStorageRK.jl | 1.3.0 |
| OrdinaryDiffEqSSPRK.jl (wet/dry test) | 1.4.0 |
| CairoMakie.jl (plotting environment only) | 0.15.17 |
| ImageMagick (`magick`, only for the 3D extrusion figures) | 7.1 |

The exact versions of all dependencies are pinned in the two `Manifest.toml` files.
The plotting environment is kept separate on purpose. Adding CairoMakie to the simulation
environment re-resolves the shared dependencies, and with the resulting versions Trixi.jl 0.12.0
failed to precompile.

Instantiate both environments once:

```bash
julia --project=.        -e 'using Pkg; Pkg.instantiate()'
julia --project=plotting -e 'using Pkg; Pkg.instantiate()'
```

To run everything at once, use `./run_all.sh` (about half an hour on an 18-core Apple Silicon machine).
It also runs a few checks that are not in the paper, and it starts 11 wet/dry runs in parallel.
The sections below list the runs for each result. Results go to `out/`, figures to `figures/`.

### Reproducibility

With the same number of threads on the same machine, reruns give identical results. With a different
number of threads, the water height in the geostrophic adjustment differs by up to about 3e-6 at
t = 100, because the floating point summation order changes. This does not affect the
values printed in the paper. The paper used 10 threads for the geostrophic reference solution, 4 threads
for the other geostrophic runs, and one thread for all channel and wet/dry runs.

## Section 5.1: Manufactured solution (Figures 2-5)

```bash
for v in novel hll llf hll_ec llf_ec; do
    julia --project=. scripts/run_mms.jl $v sub
    julia --project=. scripts/run_mms.jl $v super
done
for v in hll_ec llf llf_ec; do      # same crash times with a smaller time step
    CFL=0.1 julia --project=. scripts/run_mms.jl $v sub out/mms_sub_${v}_cfl0.1
done
julia --project=plotting plotting/plot_mms.jl
```

`hll` and `llf` use the same flux at the boundaries and the interior interfaces. `hll_ec` and `llf_ec`
combine that boundary treatment with the entropy conservative interior flux, as `novel` does.

| variant | subcritical | supercritical |
|---|---|---|
| `novel` | completes | completes |
| `hll` | completes | completes |
| `hll_ec` | crashes at t ≈ 1.88 | completes |
| `llf` | crashes at t ≈ 1.07 | completes |
| `llf_ec` | crashes at t ≈ 0.69 | completes |

The crashes are expected. The script catches them and still writes its output.

## Section 5.2: Geostrophic adjustment (Figures 6-9)

```bash
julia -t 4  --project=. scripts/run_lake_at_rest.jl               # lake at rest
julia -t 4  --project=. scripts/run_geo_diagnostics.jl outflow    # energy history, CFL = 0.5
julia -t 4  --project=. scripts/run_geo_diagnostics.jl switch
julia -t 10 --project=. scripts/run_geo.jl ref                    # reference on [-40,40]², about 16 min
for v in outflow switch classic wall; do                          # fixed time step 0.01
    julia -t 4 --project=. scripts/run_geo.jl $v                  # classic crashes (expected)
done
julia scripts/reflection.jl
julia --project=plotting plotting/plot_energy.jl
julia --project=plotting plotting/plot_geo.jl
```

- `outflow`: novel subcritical outflow flux on all boundaries.
- `switch`: switches pointwise between the novel outflow and inflow fluxes on the sign of v_n. The paper
  only quotes the energy difference to `outflow` (less than 3e-5). `reflection.jl` needs the output of this run.
- `classic`: standard outflow treatment with the HLL flux. It crashes between t = 13 and 14.
- `wall`: slip walls, i.e., a fully reflecting boundary.

Maximum errors of the lake at rest at t = 10:

| variant | h | h v1 | h v2 |
|---|---|---|---|
| novel fluxes | 3.2e-13 | 1.9e-11 | 2.0e-11 |
| slip walls | 3.3e-13 | 1.9e-11 | 2.0e-11 |
| novel fluxes, exact metric terms | 1.1e-14 | 4.1e-14 | 5.1e-14 |

Root mean square difference of h to the reference solution:

| t | `outflow` | `wall` |
|---|---|---|
| 20 | 7.4e-3 | 2.1e-2 |
| 55 | 4.7e-3 | 2.1e-2 |

## Section 5.3: Wetting and drying at an open boundary (Figures 10-11)

```bash
for v in ref novel hll wall curved sealevel sealevel_noref; do    # ref takes about 5 min
    julia --project=. scripts/run_island.jl $v
done
julia scripts/island_error.jl
julia --project=plotting plotting/plot_island.jl
```

Use one thread per run, because the limiter failed with several threads on Apple Silicon. The runs are
independent and can be started in parallel.

- `ref`: reference solution on [-4,4]².
- `novel`, `hll`, `wall`: novel fluxes, external state imposed with HLL, and slip walls.
- `curved`: novel fluxes with the curved right boundary x = 1 + 0.1 sin(2πy).
- `sealevel`: heights measured from the still water level, with the reference level b_ref = -0.3.
- `sealevel_noref`: the same without b_ref. It stops between t = 0.4 and 0.5, because α becomes complex (expected).

Root mean square difference of h to the reference solution:

| t | `novel` | `hll` | `wall` | `sealevel` |
|---|---|---|---|---|
| 0.5 | 2.8e-2 | 7.7e-3 | 1.4e-1 | 2.6e-2 |
| 3.0 | 3.3e-3 | 3.1e-3 | 8.9e-2 | 3.2e-3 |

`out/island_novel/summary.txt` lists how often each flow regime and dry nodes occurred at the boundary.
Its `min_slack` is the smallest margin in the entropy bound and must not be negative beyond round-off.

## Figures

| paper | files in `figures/` | script in `plotting/` |
|---|---|---|
| Figure 2 (b) | `mms_bottom.png` | `plot_mms.jl` |
| Figure 3 | `mms3d_sub_{novel_ec,hll_hll,hll_ec,llf_llf}.png` | `plot_mms.jl` |
| Figure 4 | `mms_super_{novel_ec,hll_ec,llf_ec}.png` | `plot_mms.jl` |
| Figure 5 | `mms_sub_error.pdf`, `mms_super_error.pdf` | `plot_mms.jl` |
| Figure 6 | `geo_bottom_energy.pdf` | `plot_energy.jl` |
| Figure 7 | `geo_novel_t{25,50,75,100}.png` | `plot_geo.jl` |
| Figure 8 | `geo_reflection.pdf` | `plot_geo.jl` |
| Figure 9 | `geo_cmp_{ref,novel,wall}_t20.png` | `plot_geo.jl` |
| Figure 10 | `island_comparison.png` | `plot_island.jl` |
| Figure 11 | `island_error.pdf` | `plot_island.jl` |

Figures 1 and 2 (a) are sketches and are not generated here.

## Output files

Each run writes to its own folder in `out/`, e.g., `out/mms_sub_novel/` or `out/geo_outflow/`.

| file | content |
|---|---|
| `summary.txt` | status of the run and key numbers, e.g., the crash time or the Froude number range |
| `coords.bin` | node coordinates and bottom topography |
| `snapshots.bin`, `fields.bin` | h, v1, and v2 at the output times (channel; geostrophic adjustment and wet/dry) |
| `error.dat` | L2 error of H over time (channel) |
| `energy.dat` | total energy over time (channel), domain averaged total energy over time (geostrophic adjustment) |
| `errors.txt` | errors per variable (lake at rest) |
| `elixir.jl` | the modified elixir that was actually run (geostrophic adjustment and wet/dry) |

`out/reflection.dat` and `out/island_error.dat` contain the root mean square differences to the
reference solutions over time. The first line of each file names the columns.

