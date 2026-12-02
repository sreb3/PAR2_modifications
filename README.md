# PAR²
PAR² is a Lagrangian solute transport simulator using a parallelized Random Walk Particle Tracking (RWPT) method.

## Getting Started
You can download the latest release of PAR² for Windows or Linux executable from [here](https://github.com/GerryR/par2/releases). Make sure your computer is equipped with an NVIDIA GPU and NVIDIA drivers are updated. You can control the simulation parameters through a YAML configuration file. Look inside the Examples folder to get started.

## Build
The following software and libraries must be installed:

* cmake (version 3.21 or higher)
* CUDA Toolkit (tested with versions 9.0 and 12.6.3)
* yaml-cpp library
* spdlog library (included in the source code)

### Compile on Linux
1. Make sure to have a valid c++ compiler (e.g., gcc)
2. Configure a release build. By default, PAR2 includes native CUDA code for
   P100, V100, A100, A40, and L40S GPUs, plus PTX for later architectures:

        cmake -S . -B Build-multiarch -DCMAKE_BUILD_TYPE=Release

3. Compile:

        cmake --build Build-multiarch --parallel 2

   To target a different set of CUDA architectures, add, for example,
   `-DCMAKE_CUDA_ARCHITECTURES="80;89"` to the configure command.

### Compile on Windows
1. Make sure to have Visual Studio 2017 installed
2. Create a build directory:

        mkdir Build  
        cd Build

2. Create MSVC solution:

        cmake -G "Visual Studio 15 2017 Win64" -T v140 -DCMAKE_BUILD_TYPE=Release -DYAML_ROOT=C:/path/to/yaml-cpp ..

3. Compile using the Developer Command Prompt for VS:

        devenv /Build Release par2.sln

## Citations
Rizzo, C. B., Nakano, A., and de Barros, F. P. J. [PAR²: Parallel Random Walk Particle Tracking Method for Solute Transport in Porous Media](https://doi.org/10.1016/j.cpc.2019.01.013) Computer Physics Communications

<!-- RESTART MODIFICATION: Document fresh runs, optional restarts, and absolute output scheduling. -->
## Restarting

Keep `simulation.steps` as the total number of timesteps from step zero.
A fresh run needs no restart settings. To restart at step 100 and finish at
step 1000, set `simulation.steps: 1000` and add:

<!-- RESTART MODIFICATION: Optional restart settings beneath simulation. -->
```yaml
    # RESTART MODIFICATION: Resume at this absolute timestep.
    restart:
        start: 100
        # RESTART MODIFICATION: Optional input CSV; relative paths use the YAML directory.
        file: output/snap-100.csv
```

<!-- RESTART MODIFICATION: Explain input defaults, output preservation, and validation. -->
Without `restart.file`, PAR2 uses `output.snapshot.file` at the restart step.
The initial particle box is needed only for fresh, initial-only runs. The old experimental
`restart.steps` is rejected; use `simulation.steps` for TOTAL duration.
Require `0 <= restart.start < simulation.steps`. Physical time stays `step * dt`.
<!-- FIRST ARRIVAL MODIFICATIONS: Concentration calculations are disabled globally. -->
Concentration summaries are disabled in this executable. The old `output.csv`
configuration is accepted and ignored; it performs no particle-count scans and
creates no summary file. Use snapshots and arrival records for later analysis.

Snapshot lists contain absolute steps: after restarting at 100,
`[0, 100, 150, 300]` produces new scheduled snapshots at 150 and 300.
Uniform skip intervals remain aligned to step zero. The starting snapshot is
not rewritten. Lists must be nonnegative and strictly increasing; skip must
be positive. Specify either steps or skip.

<!-- RESTART MODIFICATION: Explain the mandatory final snapshot and stochastic checkpoint. -->
The final step is always saved even if omitted from the requested schedule.
Intermediate snapshots retain PAR2's CSV format and original precision.
The final CSV uses `max_digits10` to round-trip every stored floating-point bit;
this preserves the existing simulation precision (currently float).
A companion, for example `snap-1000.csv.checkpoint`, stores binary positions,
all 65,536 shared cuRAND states including cached normal draws, the absolute
step, compatibility metadata, a model signature, and a payload checksum.
<!-- FIRST ARRIVAL MODIFICATIONS: Preserve sparse identity and mode independently of CSV row positions. -->
Current checkpoints also save permanent particle IDs and the next unused ID.
Every snapshot receives a `.meta` companion containing the mode, plane, step,
total ever released, and active count. Keep this file when moving a CSV to restart it.
The binary file is published after a complete temporary-file write.
When snapshot output is disabled, final files default to `checkpoint-1000.csv`
and `checkpoint-1000.csv.checkpoint` beside the YAML file.
Output directories must already exist, as in the original PAR2.

<!-- RESTART MODIFICATION: Define exact-continuation requirements and approximate fallback. -->
Restart loading prefers the binary companion. If it is absent, damaged, or
incompatible, PAR2 logs a warning and tries the CSV. Invalid or incomplete
CSVs are rejected. An interrupted run can resume from its latest completed
snapshot; timesteps never saved cannot be recovered.

For exact continuation retain the same executable, CUDA toolchain, GPU
architecture, particle count, grid, velocity field, timestep, and physics.
The loader checks the step, scalar and generator sizes, CUDA/compiler
versions, GPU architecture, numerical model, and checksum. It does not
embed the executable or velocity file. Exactness across builds or hardware
is not promised.

CSV-only restarts are approximate because positions may be rounded and RNG
states are absent. Without simulation.seed, an independent seed is selected.
Explicitly reusing the original seed replays its random stream and does not
reproduce the original continuation.
<!-- MODIFICATION: CONTINUOUS - Timed restarts resume future releases without repeating saved ones. -->
Restart loading does not repeat saved releases; scheduled future releases continue normally.

<!-- RESTART MODIFICATION: Document the separate regression tests and their invocation. -->
Restart validation lives in `Tests/`. `checkpoint_test.cpp` checks binary
round trips and configuration validation without a GPU; compile it with C++11
and the same yaml-cpp include/library settings used for PAR2, then run it with
an existing test-artifact directory as its only argument. To compare an
uninterrupted simulation with a split stochastic run on a GPU, use:

<!-- RESTART MODIFICATION: Run the stochastic regression suite against the built executable. -->
```bash
python3 Tests/restart_regression.py Build-restart/par2
```

<!-- MODIFICATION: CONTINUOUS - Unify initial and continuous sources with three matching inputs. -->
## Particle sources

Specify three matching lists under `simulation.particles`: `start` contains
the boxes, `times` contains each source's list of inclusive timestep intervals,
and `rate` contains particles released per active timestep.

<!-- MODIFICATION: CONTINUOUS - Example two-source input with unequal populations. -->
```yaml
simulation:
    # MODIFICATION: CONTINUOUS - Mix an initial release and a source with two active periods.
    particles:
        rate: [3000, 100]
        times:
            - [[0, 0]]
            - [[10, 20], [40, 50]]
        start:
            - p1: [5, 49, 4.9]
              p2: [7, 50, 5.1]
            - p1: [5, 51, 4.9]
              p2: [7, 52, 5.1]
```

<!-- MODIFICATION: CONTINUOUS - Explain allocation, validation, compatibility, and restart interaction. -->
All three lists must have the same length and cannot be empty. Each source
needs at least one `[start, end]` pair of nonnegative integer timestep numbers,
with `start <= end`. Both endpoints are inclusive: `[10, 12]` releases at
steps 10, 11, and 12. A source with `[[0, 0]]` releases only at step zero.
Overlapping intervals for the same source are treated as a union, not multiple
releases at the same step. Intervals can extend beyond the current final step,
allowing a shorter run to be restarted later with a longer total duration.

Rates must be nonnegative integers and at least one must be positive.
A zero-rate source is permitted. The cumulative population through the final
step must not exceed 2,147,483,647. Coordinates must be finite, with `p1 <= p2`
on each axis; identical corners define a point source. Particles are uniform
within each box; new particle IDs are appended in release-step and source order.
Overlapping boxes are allowed.

<!-- MODIFICATION: CONTINUOUS - Specify the release/output/movement ordering and changing denominator. -->
At each timestep, PAR2 releases new particles, writes requested snapshots and
concentration outputs, then moves all particles forward. The final step also
gets its scheduled release before the final snapshot/checkpoint, with no move
afterward.
<!-- FIRST ARRIVAL MODIFICATIONS: Disable concentration calculations rather than redefine their denominator. -->
Concentration calculations are disabled in both ordinary and first-arrival runs.

<!-- MODIFICATION: CONTINUOUS - Preserve initial-only inputs and define timed restart requirements. -->
The existing `N` scalar or list remains supported: with no `times`, all its
counts are released at step zero. Use `rate` instead of `N` for new scheduled
inputs; do not supply both. Legacy initial-only restarts may omit their boxes
and use a scalar saved total, as before.

Timed restarts must retain their `start`, `rate`, and `times` inputs. The loader
predicts the population already released through the saved step and validates
that population against the snapshot. It skips reinjection at that saved step,
then resumes future scheduled releases. Exact checkpoints also fingerprint
the source geometry and schedule; changing either causes CSV fallback with a
warning. Keep the original past schedule for a valid restart. The schedule
is supplied by the YAML; it is not embedded in the checkpoint. A run saved
before its first release can also restart with an empty population.

<!-- MULTI-SOURCE MODIFICATION: Provide GPU validation for explicit counts and combined restarts. -->
`Tests/multisource_test.cpp` validates source input without a GPU; compile it
using the same settings as `Tests/checkpoint_test.cpp`. On an NVIDIA GPU, run:

<!-- MULTI-SOURCE MODIFICATION: Check populations, legacy behavior, and exact multi-source restarts. -->
```bash
python3 Tests/multisource_regression.py Build-restart/par2
```

<!-- MODIFICATION: CONTINUOUS - Validate inclusive timing and exact continuation of growing populations. -->
`Tests/source_schedule_test.cpp` checks timing, parsing, and population prediction
without a GPU. On a GPU, the following also checks the release/output ordering,
CSV fallback, an active-source restart, empty checkpoints, and large releases:

<!-- MODIFICATION: CONTINUOUS - Run the scheduled-source integration suite. -->
```bash
python3 Tests/continuous_regression.py Build-restart/par2
```

<!-- FIRST ARRIVAL MODIFICATIONS: Configure an optional absorbing x-plane. -->
## First-arrival control plane

The ordinary mode remains the default. To stop tracking a particle after its
first detected arrival at an x-plane, add:

<!-- FIRST ARRIVAL MODIFICATIONS: The plane spans the full domain in y and z. -->
```yaml
simulation:
    # FIRST ARRIVAL MODIFICATIONS: Absorb particles moving toward larger x values.
    control plane:
        first arrival: true
        x: 50.0
```

<!-- FIRST ARRIVAL MODIFICATIONS: Document detection, ordering, and active-only storage. -->
The plane must lie within the domain's x extent. `x >= plane` counts as arrival.
Particles released on or beyond the plane arrive immediately at their release
step. After movement from step n to n+1, crossings are recorded at n+1 before
snapshots are written. The log stores the detected endpoint and `step * dt`,
without interpolation. An endpoint can overshoot the plane or domain edge;
it is recorded and removed rather than rejected by the closed x boundary.
Cross-and-return excursions entirely within a timestep are not resolved.

Snapshots contain only active particles, sorted by permanent ID, with gaps for
departed particles. IDs are never renumbered or reused. Arrived particles are
removed with order-preserving compaction. Movement and snapshots then operate
on fewer particles. GPU vector capacity may be retained for future releases;
removal reduces logical array lengths and file size without requiring a GPU
allocation/deallocation after every crossing.

<!-- FIRST ARRIVAL MODIFICATIONS: Always provide a mode-marked arrivals file. -->
Every successful run writes `arrivals.csv` next to its YAML file unless a path
is supplied under `output.arrivals.file`. An ordinary run contains exactly:

<!-- FIRST ARRIVAL MODIFICATIONS: A disabled marker carries no arrival rows. -->
```text
# first_arrival=false
```

<!-- FIRST ARRIVAL MODIFICATIONS: Define first-arrival records and continued segments. -->
First-arrival logs start with comments identifying the enabled mode, plane,
and restart step, followed by the columns `id,step,time,x coord,y coord,z coord`.
Each particle is recorded once. Records are ordered by timestep, then permanent
ID within that timestep. Restarted segments use `arrivals.restart-100.csv`
when restarting at step 100, preserving the original file. To combine a
continued trajectory, keep original arrival records through the restart step,
then append the continued segment's records. Repeating the same restart and
filename overwrites that segment's output.

<!-- FIRST ARRIVAL MODIFICATIONS: Define strict compatibility independently of approximate fallback. -->
The snapshot `.meta` file is checked before attempting either binary or CSV
restoration. Switching between first-arrival and ordinary mode is a hard error
in either direction. Changing the plane for a first-arrival restart is also a
hard error. These checks cannot be bypassed by CSV fallback. The saved active
count and total released preserve sparse identities and future source IDs.

Older snapshots without `.meta` require an explicit declaration that they came
from an ordinary run. This declaration is invalid when first arrival is enabled:

<!-- FIRST ARRIVAL MODIFICATIONS: Explicit compatibility opt-in for pre-metadata ordinary runs. -->
```yaml
simulation:
    # FIRST ARRIVAL MODIFICATIONS: Only use this declaration for known older ordinary runs.
    restart:
        start: 100
        original run: true
        file: output/snap-100.csv
```

<!-- FIRST ARRIVAL MODIFICATIONS: Retain existing RNGs with deterministic packed processing. -->
The existing 65,536 cuRAND generator states are retained. Generator assignment
uses current batch position, while permanent IDs identify trajectories. Stable
compaction and fixed release order allow repeatability with the same seed,
inputs, executable, and GPU environment. Individual trajectories need not match
between ordinary and first-arrival modes. Exact checkpoints save generator
states and packed particle identity/order for continuation within the same mode.

<!-- FIRST ARRIVAL MODIFICATIONS: Provide CPU and GPU validation entry points. -->
`Tests/first_arrival_test.cpp` checks metadata and checkpoint identity on the CPU.
The executable integration suite checks both modes, reproducibility, restart
compatibility, arrivals logs, and continuous injection:

<!-- FIRST ARRIVAL MODIFICATIONS: Run the GPU integration suite. -->
```bash
python3 Tests/first_arrival_regression.py Build-restart/par2
```

<!-- FIRST ARRIVAL MODIFICATIONS: Check known uniform-flow crossings separately. -->
`Tests/first_arrival_gpu.cu` additionally checks known uniform flow, including
movement past the closed domain edge, compaction, sparse CSV import, and exact
restart of shared generator states. Compile it with the CUDA compiler used
for PAR2 and run it with an existing artifact directory as its only argument.

<!-- RETARDATION MODIFICATION: Document fixed per-particle equilibrium retardation. -->
### Particle retardation

<!-- RETARDATION MODIFICATION: Define the optional group input and its relationship to existing source lists. -->
Add `simulation.particles.retardation` to assign fixed retardation factors. It contains one group list for each source, in the same order as `rate` (or legacy `N`), `times`, and `start`. Each group's `count` is a nonnegative integer; the counts in each source must sum to that source's rate/N. Factors must be finite and at least 1. Omitting `retardation` gives every particle R=1 and retains the existing CSV columns.

<!-- RETARDATION MODIFICATION: Show a mixed continuous source and a second initial-only source. -->
```yaml
simulation: # RETARDATION MODIFICATION: Source example; retain the other simulation settings.
    particles: # RETARDATION MODIFICATION: Keep the existing parallel source lists.
        rate: [10000, 500] # RETARDATION MODIFICATION: Number released per active step for each source.
        times: [[[0, 100]], [[0, 0]]] # RETARDATION MODIFICATION: Inclusive windows; second source is initial-only.
        start: # RETARDATION MODIFICATION: One box or line per source.
            - {p1: [5, 49, 5], p2: [5, 51, 5]} # RETARDATION MODIFICATION: First source line.
            - {p1: [7, 49, 5], p2: [7, 51, 5]} # RETARDATION MODIFICATION: Second source line.
        retardation: # RETARDATION MODIFICATION: One list of groups for each source.
            - [{count: 2000, factor: 1}, {count: 3000, factor: 2}, {count: 5000, factor: 5}] # RETARDATION MODIFICATION: Counts sum to 10000.
            - [{count: 500, factor: 3}] # RETARDATION MODIFICATION: Counts sum to 500.
```

<!-- RETARDATION MODIFICATION: Explain physical scaling and GPU execution. -->
Each release repeats its source's group counts. Within a release, permanent IDs are assigned in source order, then group order. Each particle retains its factor for its lifetime. The model assumes constant, linear equilibrium retardation: transport uses `dt/R` for both advective/dispersion drift and dispersion variance. Random displacement therefore scales by `1/sqrt(R)`. Water velocities and dispersion fields are unchanged. The global clock, source windows, and snapshot schedule still use `dt`. Movement uses the existing GPU kernel and RNG draws, with one extra stored factor per active particle and one division per movement update. Control-plane compaction carries factors with particle IDs.

<!-- RETARDATION MODIFICATION: Document output formats and compatibility rules. -->
When groups are specified, snapshots and first-arrival logs append a `retardation factor` column. Intermediate coordinates retain their existing rounding, but factors always use enough digits to round-trip. Final checkpoints store exact factor bytes along with positions, IDs, and RNG states (checkpoint version 3). New snapshot metadata stores the group signature (metadata version 2). Keep the original groups and source inputs when restarting; added, removed, or changed groups are rejected before checkpoint/CSV fallback. CSV fallback requires the factor column for retarded runs and preserves those factors even when exact RNG state is unavailable. Old checkpoints and metadata remain readable for inputs that omit retardation. Ordinary runs still write only the disabled marker to their arrivals file.

<!-- RETARDATION MODIFICATION: Identify focused validation and GPU commands. -->
`Tests/retardation_test.cpp` checks parsing, invalid groups, legacy compatibility, factor corruption detection, and exact saved-state round-trips without a GPU; compile it using the same YAML library settings as `Tests/checkpoint_test.cpp`. `Tests/retardation_gpu.cu` checks known advective movement, stochastic scaling against a smaller-timestep reference, repeated releases, compaction, CSV fallback, and exact restart. Compile it with the CUDA compiler and architecture settings used for PAR2. The executable integration check runs with:

<!-- RETARDATION MODIFICATION: Rebuild and exercise retarded source populations on a GPU. -->
```bash
cmake --build Build-restart --parallel 2 # RETARDATION MODIFICATION: Build the updated PAR2 executable.
python3 Tests/retardation_regression.py Build-restart/par2 # RETARDATION MODIFICATION: Run end-to-end GPU checks.
```
