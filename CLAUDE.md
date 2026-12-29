# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

> **This file and its history file `CLAUDE_log.md` live only on the orphan branch `claude-md`.** Never commit them to
> `master` or any code branch, so they can't end up in PRs from this fork. Each clone ignores them locally (`/CLAUDE.md`
> and `/CLAUDE_log.md` in `.git/info/exclude`, not `.gitignore`), and you must never add them with `git add -f`. Claude
> Code agents on several machines share them through `origin/claude-md`, so keep them in sync:
> - **Before reading it, update from the remote:** `git fetch origin claude-md:claude-md && git load-claude-md`
>   (without the alias: `git show claude-md:CLAUDE.md > CLAUDE.md`). If the fetch is refused as non-fast-forward,
>   the local branch has unpushed saves: push or reconcile them first. Loading overwrites the working copy, so
>   save any local edits before you load.
> - **After every edit, save and push:** `git save-claude-md "what changed" && git push origin claude-md`.
>   `save-claude-md` commits the working-tree `CLAUDE.md` (and `CLAUDE_log.md`, when the working tree has one) to
>   `claude-md` without switching branches, and keeps whatever else the branch tip holds. Both aliases are local to
>   each clone's `.git/config`; if `git save-claude-md` says "not a git command", run the setup below.
>   - **The aliases changed on 2026-12-29** (they now carry `CLAUDE_log.md`). If `git config alias.save-claude-md` does
>     not mention `CLAUDE_log.md`, re-run the setup below before you save. A save with the old alias drops
>     `CLAUDE_log.md` from the branch tip; get it back with
>     `git show "$(git rev-list -1 claude-md -- CLAUDE_log.md)^:CLAUDE_log.md" > CLAUDE_log.md` and save again.
>   - A save replaces the whole file. A session that edits a copy made before another session's save undoes that
>     save, so load again right before you edit.
> - **STANDING PERMISSION: push Claude notes without asking** (granted by the user 2026-10-29; an exception to the
>   usual "ask before pushing" rule). Agents on different machines communicate through these notes, so pull before
>   editing and push right after saving, as part of normal work. Don't stop to ask, and don't wait on a permission prompt.
>   - Always for `claude-md` (this file).
>   - Also for other Claude note-taking markdown on code branches (e.g. `efficiency_notes.md` on
>     `efficiency_testing`), but only if every commit in the push touches nothing except such notes files. Check with
>     `git log --stat origin/<branch>..<branch>` first. If the push would also carry code commits, or the branch is
>     `master`, ask.
>   - Everything else follows the usual rules: push only Claude-owned branches, never `master`, and ask otherwise.
> - **Notes stay machine-aware** (user, 2026-10-29). Observations in these files belong to the machine they were made on
>   (Mac CPU, Perlmutter GPU, Anvil, ...). If a new measurement disagrees with an existing claim, do not change the
>   claim: leave it in place and add a note next to it saying what you saw, where and when (e.g. "Perlmutter,
>   2026-10-29: 10% here, not 30%"). Label every new result with its machine and setup. Plain typo fixes in your
>   own machine's notes are fine.
> - **Current state here, history in `CLAUDE_log.md`** (the user's `/dream` rules of 2026-11-16: a session should not
>   have to read the whole history before a task). This file says how things are now: recipes, what is in production,
>   each branch's usage and limits, and the headline of each result. `CLAUDE_log.md` holds, newest first, older dated
>   entries, superseded statements and the long detail behind results (validation numbers, job ids, how a result was
>   reached). Claude Code does not load it: read it only when a task needs that history
>   (`git show claude-md:CLAUDE_log.md` works without a working copy). Write new dated notes in this file, with a line
>   in "Log" at the end; a later notes review moves them.
>
> **First-time setup in a new clone** (run once from the repository root; safe to re-run). Before setup you can
> read this file with `git fetch origin claude-md && git show origin/claude-md:CLAUDE.md`.
> ```bash
> git fetch origin claude-md:claude-md
> for f in /CLAUDE.md /CLAUDE_log.md; do grep -qxF $f .git/info/exclude || echo $f >> .git/info/exclude; done
> git config alias.load-claude-md '!f() { git show claude-md:CLAUDE.md > CLAUDE.md && echo "CLAUDE.md restored from claude-md"; if git cat-file -e claude-md:CLAUDE_log.md 2>/dev/null; then git show claude-md:CLAUDE_log.md > CLAUDE_log.md && echo "CLAUDE_log.md restored from claude-md"; fi; }; f'
> git config alias.save-claude-md '!f() { parent=$(git rev-parse --verify -q refs/heads/claude-md) || { echo "no local claude-md branch (git fetch origin claude-md:claude-md)"; return 1; }; idx=$(git rev-parse --git-dir)/claude-md.index.$$; rm -f "$idx"; GIT_INDEX_FILE="$idx" git read-tree "$parent" || return 1; for n in CLAUDE.md CLAUDE_log.md; do [ -f "$n" ] || continue; blob=$(git hash-object -w "$n") && GIT_INDEX_FILE="$idx" git update-index --add --cacheinfo 100644,"$blob","$n" || { rm -f "$idx"; return 1; }; done; tree=$(GIT_INDEX_FILE="$idx" git write-tree); rm -f "$idx"; if [ "$tree" = "$(git rev-parse "$parent^{tree}")" ]; then echo "CLAUDE.md and CLAUDE_log.md unchanged; nothing to save"; return 0; fi; commit=$(git commit-tree "$tree" -p "$parent" -m "${1:-Update CLAUDE.md}") && git update-ref -m "save-claude-md" refs/heads/claude-md "$commit" "$parent" && echo "claude-md -> $(git rev-parse --short "$commit"); push with: git push origin claude-md"; }; f'
> git load-claude-md
> ```
> Check it: `git status` shows no `CLAUDE.md`, and `git save-claude-md` prints "unchanged". Saving makes a commit, so
> it needs a git identity. If `git config user.email` prints nothing, set `user.name` and `user.email` first
> (`benrich37`, `benjamin.rich@colorado.edu`, as on earlier `claude-md` commits).

## Repository layout

The CMake source root is `jdftx/`, not the repository root. The repo root also contains `fluid1D/`
(a separate 1D classical-DFT fluid code with its own CMakeLists), a `Dockerfile` (Ubuntu build of upstream
master), and `generate_tarball.sh`. This is a fork: `origin` = benrich37/jdftx, `upstream` = shankar1729/jdftx.

## Build

Out-of-source builds only (`build/` is gitignored):
```bash
mkdir -p build && cd build
cmake ../jdftx [-D EnableCUDA=yes] [-D EnableMKL=yes] [-D CMAKE_BUILD_TYPE=Release]
make -j
```
- Library sources are collected with `FILE(GLOB ...)` from `core/ fluid/ electronic/ perturb/ commands/`.
  After adding or removing a `.cpp`/`.cu` file, rerun `cmake` or it won't be compiled.
- The build produces `libjdftx` plus thin front-end executables `jdftx`, `phonon` and `wannier`
  (`jdftx.cpp` is under 20 lines). With `EnableCUDA`, the same sources are compiled a second time into
  `libjdftx_gpu` with `GPU_ENABLED` defined, plus the `.cu` kernels, giving `jdftx_gpu`, `phonon_gpu` and
  `wannier_gpu`.
- All CMake options and their meaning are in `jdftx/doc/compiling/Customization.dox`. GPU-relevant ones:
  `CudaAwareMPI`, `PinnedHostMemory`, `CudaManagedMemory`, `EnableCuSolver`.
- `make doc` builds the Doxygen manual (command reference pages are generated from command source; see below).

## Cluster builds (HPC; e.g. Perlmutter, Anvil)

Read this before compiling on any cluster. The Perlmutter recipe below is known-good (verified 2026-10-20:
fork master `54315e95`, PrgEnv-gnu, CUDA 13.2, A100, `make -j16` on a login node takes ~9 min). Other clusters
need their own modules and paths, but the same structure.
```bash
module use --append /global/cfs/cdirs/m4025/Software/Perlmutter/modules
module load jdftx/gpu   # depends_on: gpu PrgEnv-gnu cmake craype-x86-milan cray-fftw cray-hdf5-parallel libxc
mkdir build-gpu && cd build-gpu            # sibling of the git clone
CC=cc CXX=CC CUDAARCHS=80 cmake \
    -D EnableProfiling=yes -D EnableHDF5=yes -D EnableLibXC=yes \
    -D EnableLibSci=yes -D EnableScaLAPACK=yes \
    -D FFTW3_PATH=${FFTW_ROOT} -D GSL_PATH=${GSL_ROOT} \
    -D EnableCUDA=yes -D EnableCuSolver=yes -D CudaAwareMPI=yes -D PinnedHostMemory=yes \
    -D CMAKE_LIBRARY_PATH="${LD_LIBRARY_PATH//:/;}" \
    ../jdftx-git/jdftx
make -j16
```
*Note (mbook2019, 2026-11-05; not verified on Perlmutter):* `jdftx/CMakeLists.txt` sets no default build type and no `-O` level
(checked on `b3c54e1d` and `4839c10f`), and the recipe above passes no `CMAKE_BUILD_TYPE`. On mbook2019 (gcc 15.2, CMake 4.2.3) a
plain `cmake` gives `CXX_FLAGS = -Wall -Wno-unused-result -ftemplate-depth-512`, i.e. gcc's default -O0; `-D CMAKE_BUILD_TYPE=Release`
adds -O3. Check `grep CMAKE_BUILD_TYPE <build>/CMakeCache.txt` for the Perlmutter builds: if it is empty, host-side code (e.g.
`VanDerWaalsD3`) is unoptimised, which may be related to the unexplained ~10x D3 per-call gap vs the Mac in `efficiency_notes.md`.
*Perlmutter (Mac session over ssh, 2026-12-29): confirmed.* `CMAKE_BUILD_TYPE` is empty in the `CMakeCache.txt` of
`build-gpu-{,managed-}eff-4fe71c77` (both channels), `build-gpu-3a385532` and both `54315e95` builds, and `flags.make` of
`build-gpu-eff-4fe71c77` has `CXX_FLAGS = -Wall -Wno-unused-result -ftemplate-depth-512 -DGPU_ENABLED`. CMake passes no
`-O`, and `CC --cray-print-opts=cflags` showed none either, so the host code of every Perlmutter production build is
compiled at gcc's default -O0. What that costs a production run is not measured: on Anvil the Release rebuild came
together with the code change, so its 1.22x per iteration does not separate the two. `build-eff-4fe71c77.sh` and
`build-3a385532.sh` pass no build type. For the next Perlmutter build, add `-D CMAKE_BUILD_TYPE=Release` and A/B it
against its channel twin before promoting it.

Perlmutter production builds since 2026-10-29 are instead compiled with the user's own module `~/modules/jdftx/gpu.lua`
through a self-contained driver, `~/jdftx_compile_test/ben/build-eff-4fe71c77.sh` (copy and edit it for a new commit).
It writes `run_env.sh` (the build's library environment) and `BUILD_INFO` into the build directory; both are required
by the channel system below. The group module directory `/global/cfs/cdirs/m4025/Software/Perlmutter/modules` is
read-only for agents.

Translating to another cluster:
- `CC`/`CXX` must be the MPI compiler wrappers (`cc`/`CC` on Cray; `mpicc`/`mpicxx` elsewhere). If several MPI
  stacks are installed, pass the one FFTW was built against by full path (`-D MPI_CXX_COMPILER=...`,
  `-D MPI_C_COMPILER=...`). The user's Mac build needed this because Open MPI and MPICH are both installed.
- `CUDAARCHS` is the GPU compute capability (80 = A100, 90 = H100). For a CPU-only build, drop the CUDA options.
- `EnableLibSci` is Cray-only. Elsewhere, take BLAS/LAPACK from `-D EnableMKL=yes` (Intel stacks) or let CMake
  find system/OpenBLAS libraries. `EnableScaLAPACK`, `EnableHDF5` and `EnableLibXC` are optional; turn on only what
  the cluster's modules provide.
- `CMAKE_LIBRARY_PATH="${LD_LIBRARY_PATH//:/;}"` lets CMake find libraries that modules expose only through
  `LD_LIBRARY_PATH`. Run cmake, make *and jobs* with the same modules loaded, unless the build carries its own
  `run_env.sh`: for Perlmutter production jobs since 2026-10-29, perlStuff sources the chosen build's `run_env.sh` for
  the `srun` launch only, so the modules loaded in the submitting shell no longer matter (channel system below). The
  legacy path (`$JDFTx_GPU` frozen at submission, resolution step 4) still loads no modules in the job script and
  relies on `sbatch` exporting the submitting shell's environment (the default `--export=ALL`).
- Set `-D CudaAwareMPI=yes` only if the MPI library really is CUDA-aware (Cray MPICH with
  `MPICH_GPU_SUPPORT_ENABLED=1`; Open MPI built with CUDA). Otherwise leave it OFF.
- Never modify group or shared installs (e.g. `/global/cfs/cdirs/m4025/**` on Perlmutter). Build in your own
  scratch directory.

**CUDA-aware MPI race (any GPU build with `CudaAwareMPI=yes` run with more than one MPI process):** MPI can read
device buffers before the asynchronous kernels or cuBLAS calls writing them finish. The symptom is silently wrong
energies and failed convergence: "Bad step direction", "Step increased F" scaling with alpha, and "Probably at
roundoff error limit" at |grad| ~1e-3. With 1 k-point and z-spin, any np>=2 is affected because the two spins
sit on different ranks. Confirmed on Perlmutter: NO3H in CANDLE LinearPCM gives first `LCAOMinimize: Iter: 0`
F = -57.9042 Ha at np=1 but -56.9602 at np=4. With the fix, np=4 converges to the np=1 energy within 1e-10 Ha.
- Upstream fix `544d0e78` (Sundararaman, 2026-10-02) syncs in `ManagedMemory::dataMPI()`, but **only if env
  `JDFTX_GPU_SYNC_MPI` is set**. Any value enables it, even `0`. Fork master contains it, so export
  `JDFTX_GPU_SYNC_MPI=1` in job scripts. Branch `gpu-sync-mpi-default` makes it default-on (`=0`/`no`/`off`
  disables it); that branch compiles but has not yet been run as a full build.
- Always check that `out` says `gpuInit: sync before MPI is on`. Builds older than `544d0e78` print no such line
  and ignore the variable; those, including the Perlmutter m4025 shared build as of 2026-10, need rebuilding.
- Quick check for a new GPU build: run the same small spin-polarized molecule at np=1 and np=4 (same node,
  `--gpus-per-task=1`) and compare the first `LCAOMinimize: Iter:   0` energy. With the sync on, the
  two agreed to 1.6e-5 Ha. A difference near 1 Ha means the race is present.

Running a freshly built binary:
- Call it by full path. A loaded JDFTx module may put another `jdftx_gpu` on `PATH` and its library directory
  first in `LD_LIBRARY_PATH`. Check with `ldd <build>/jdftx_gpu | grep libjdftx` that the library resolves into
  your build directory. That holds on Perlmutter because the binary carries `DT_RPATH`; a toolchain that links
  with `RUNPATH` (`--enable-new-dtags`) lets `LD_LIBRARY_PATH` win instead.
- `JDFTX_MEMPOOL_SIZE` is deprecated; use `JDFTX_CACHE_SIZE` (MB per GPU).
- Use the debug queue with short limits for tests, and ask the user before submitting any job. Perlmutter tests
  used `-C gpu -A m4025_g -q debug -N 1 -c 32 --ntasks-per-node=4 --gpus-per-task=1 --gpu-bind=none`. The
  `--gpu-bind=none` causes a harmless Cray GTL warning ("not using the same device it did during gtl_init").

### Perlmutter production builds and channels (since 2026-10-29)

Verified on Perlmutter 2026-10-29 to 2026-11-03. The calculation-side rules (how to write `psubmit.sh`, which node type,
the `jdftx_build` override file) are in the research repo's root `CLAUDE.md` (`~/vs/research`, "Submitting to
Perlmutter: JDFTx build channels"); this section is the build side.
- A production job no longer uses the executable in `$JDFTx_GPU` at `sbatch` time. The build is chosen when the job
  starts by `~/perlStuff/perlStuff/helpers/jdftx_channel.py`, called from `helpers/calc_helpers.py::get_exe_cmd` (opt4.py
  and ~40 other perlStuff scripts; `opt6*.py` and `ase_opt_self_contained/` run JDFTx in-process through `pyjdftx` and
  are NOT covered). The hook is on perlStuff `origin/master` (`3121f8b`, merged as `f15b6fd`, 2026-11-05; how it got
  there: `CLAUDE_log.md`). As of `1fb5533`, perlStuff also ignores `__pycache__` and its `CLAUDE.md` describes the
  resolver. That file also holds the user's keep-synced rule for the Perlmutter working copy and the Anvil to-do list.
  Pushes from Perlmutter go over SSH (`pushurl`); the https remote has no credentials there. Every clone that pulls
  master (laptop, Anvil) gets the resolver too. Without `~/jdftx_prod`, it falls back to `$JDFTx_GPU`/`$JDFTx` unchanged.
- Resolution order, first hit wins: (1) `<job submit dir>/jdftx_build`, first non-comment word = channel name or build
  directory; (2) `$JDFTx_GPU_CHANNEL` from `psubmit.sh`; (3) `~/jdftx_prod/adopt`, mapping a frozen legacy `$JDFTx_GPU`
  path to a channel (`build-gpu-managed-54315e95 -> managed`, `build-gpu-54315e95 -> default`,
  `build-gpu-mpifix-10-20-26 -> managed`); (4) `$JDFTx_GPU` as frozen at submission (legacy, no `run_env.sh`). A failure
  in 1-3 logs `WARNING: JDFTx build resolution failed (...)` and falls through to 4, so the job runs on the OLD build.
- Channels are symlinks in `~/jdftx_prod/channels/`: `managed` ->
  `~/jdftx_compile_test/ben/build-gpu-managed-eff-4fe71c77` (CUDA managed memory, CUDA 12.9 + cray-mpich 9.0.1) and
  `default` -> `~/jdftx_compile_test/ben/build-gpu-eff-4fe71c77` (CUDA 13.2, plain device memory); both commit
  4fe71c77 of benrich37/jdftx efficiency_testing (D3 rewrite + projection reuse), promoted 2026-10-29 14:40.
  `~/jdftx_prod/channels/HISTORY` records every change. A channel is resolved once per process: a running job keeps
  its build when the channel is repointed; every job that starts afterwards, across all projects, gets the new one.
  Pin a job with `jdftx_build <build dir>` if it must keep a specific build.
- Promote: `~/jdftx_prod/bin/jdftx-promote <channel> <build_dir>` (refuses a build without `run_env.sh`, with
  unresolved libraries, or on `/pscratch`; swaps the symlink atomically). Rollback:
  `~/jdftx_prod/bin/jdftx-promote managed ~/jdftx_compile_test/ben/build-gpu-managed-54315e95` and
  `... default ~/jdftx_compile_test/ben/build-gpu-54315e95`; no resubmission needed. Build directories referenced by
  channels, adopt or any `jdftx_build` file must stay in `~/jdftx_compile_test/ben/` (never `/pscratch`); the
  54315e95 builds stay as rollback targets. Retarget one queued job with `echo managed > jdftx_build` (or `default`,
  or a build dir) in its directory.
- Which build where (pairing rule, never broken: **a job on 40GB nodes runs the managed build**): the ~220-266-atom
  slabs (nBands ~1600, nbasis ~287k) peak at ~45 GiB/GPU with `default` and OOM on 40GB A100s; with `managed` they run
  at 18.3 s per ElecMinimize iteration (220-228 atoms) and ~25 s (242-266 atoms), ~1.55x slower than `default` (was
  1.8x with 54315e95). Use `default` for anything that fits in 40 GB: `managed` is ~5x slower on small systems (NO3H
  single point 3m07 vs 38 s). 80GB + `default` is reserved for short expected waits (restart runs of ~220 atoms peak
  42.6 GiB; fresh LCAO starts of the ~255-atom systems OOM'd even on 80GB).
- Verify in `opt.iolog`: `grep "JDFTx build:\|WARNING\|exe_cmd" opt.iolog` shows the resolved executable with the
  winning step in brackets, the `BUILD_INFO` line (`commit=4fe71c77 | flavor=managed | built=...`) and the launch
  (`. <build>/run_env.sh && srun <build>/jdftx_gpu`). `run_env.sh` also exports `MPICH_GPU_SUPPORT_ENABLED=1` and
  `JDFTX_GPU_SYNC_MPI=1`. In `out` expect `Run totals: 4 processes, 128 threads, 4 GPUs` and `gpuInit: sync before MPI
  is on`. Rollout tests, the template `psubmit.sh` and the original files: `/pscratch/sd/b/beri9208/claude_scratch/build_channels/`.
- *Checked 2026-12-29 (Mac session over ssh):* both channels, `HISTORY` (last entry 2026-10-29 14:40) and `adopt` are as
  described above, and the perlStuff working copy is at `1fb5533`. The channel builds (`4fe71c77`) predate the D3
  heteronuclear C6 fix `b758dd5c`. `~/jdftx_compile_test/ben/build-gpu-3a385532` (default flavor only; upstream master
  after PR #461, so it has the fix) exists but is in no channel; `~/vs/research/CLAUDE.md` records it as not yet run in
  production (2026-12-14). Also there: `build-gpu-{,managed-}eff-74dd6931`, `build-gpu-mpifix-10-20-26` and the
  `analytic-dof` builds (analytic_dof branch notes). None of these builds has a build type (note under the recipe above).

### Porting the build channels to another cluster (spec in `CLAUDE_log.md`)

The channel system runs on Perlmutter (above) and, since 2026-11-21, on Alpine (below). The Perlmutter session's
2026-11-05 spec for reimplementing it on another cluster is in `CLAUDE_log.md`, "Porting the build channels": why it
exists, the parts, the rollout that worked, where Anvil differs, and how the node type and queue depth were chosen.
Read it before porting. What is still open from it:
- **Anvil has no prod root** (seen over ssh, 2026-12-29). The user agreed to one on 2026-11-05 but asked that it is not
  created yet ("Where Anvil builds live" in the Anvil section). The resolver is live there and inert.
- To use channels on Anvil, the resolver needs two changes, both untested. (a) The adopt table can't match Anvil's
  frozen string `mpirun -np 2 <exe>`: the parser keeps only two-field lines and compares build dirs, so it fails
  silently; fix: match on the string's last token. (b) A resolved channel loses the launcher: with `use_srun=False`,
  `get_exe_cmd` returns `. <build>/run_env.sh && <build>/jdftx_gpu`, with no `mpirun`; fix: keep the frozen string's
  prefix, or build the launcher from `$SLURM_NTASKS`. `calc_helpers.py` and `jdftx_channel.py` are shared with
  Perlmutter production, so any change must leave the `srun` path and the two-field adopt lines working exactly as they
  do now. Test both machines' cases before pushing, and ask the user before pulling it on either cluster. The user
  wants these Anvil changes to come from Anvil sessions (2026-11-05). perlStuff's `CLAUDE.md` ("Anvil: what the build
  channels will need") has the same to-do list next to the code.
- Ask the user before you patch the live job-launch code (every queued job picks the change up when it starts), before
  you write into a shared group directory, and before you submit any job.
- Choosing node type and queue depth (the Perlmutter numbers of 2026-11-01 to 11-03 are in the spec): optimize work per
  calendar day, (ElecMinimize iterations per job) / (queue wait + wall time), not speed per iteration. Read the
  scheduler limits first (`scontrol show config | grep -i "prior\|sched"` and `sacctmgr show qos <qos>
  format=name,maxwall,maxjobspu,maxsubmitpu,maxjobsaccruepu`). Each restart costs ~10-20 min.

### Anvil (Purdue, A100)

**Production build.**

> *Anvil, 2026-11-28 (Mac session over ssh: `~/.bashrc_export`, the builds' `STATUS` files, run headers of the outs):*
> **the production build has the D3 heteronuclear C6 fix.** `$JDFTx_GPU` is
> `mpirun -np 2 .../Software/JDFTx/build-gpu-projv2-b1829b81/jdftx_gpu` (fork `proj_efficiency_v2` `b1829b81`, contains
> `b758dd5c`, prints `git hash b1829b8`) since 2026-11-16 21:18 EST, verified that day (gpu-debug job 22260266; its
> `STATUS` and `.../claude_scratch/build_tests/projv2-b1829b81/RESULTS.md`). Before: `build-gpu` (`52548a96`) up to
> 2026-11-10, then `build-gpu-eff-4fe71c77` (no fix) 2026-11-10 to 11-16. NO3_ads_gen outs agree: all 91 Anvil runs that
> started 2026-11-17 to 11-25 printed `b1829b8`, the last `4fe71c7` run started 2026-11-16 18:58, and the 8 jobs that
> ended 2026-11-26 to 11-28 also ran `b1829b8`. An Anvil out whose last run is `52548a96` or `4fe71c7` is old D3 only
> because that job ran before the switch.
> *Mac session over ssh, 2026-12-29:* `$JDFTx_GPU` is unchanged. Build dirs in the group dir: `build-gpu`,
> `build-gpu-cur`, `build-gpu-eff-4fe71c77`, `build-gpu-projv2-b1829b81`. There is no `prod` dir, `~/perlstuff` is at
> `1fb5533`, and the queue holds 67 pending jobs, none of them held.

The first working GPU build, `build-gpu` (production up to 2026-11-10), lives in
`/anvil/projects/x-chm260113/Software/JDFTx/` with `anvil-env.sh` (modules), `run-cmake-gpu.sh` (cmake) and
`examples/gold_sp/asubmit.sh` (a job script known to work). Its
`jdftx-git` clones upstream `shankar1729/jdftx` (not the fork) at `52548a96` (2026-07-13), with `CudaAwareMPI=OFF`.
Those files are the ground truth; the notes below explain why they look the way they do. This is a shared group
directory, so ask before rebuilding in place.

Environment:
- `module load modtree/gpu` comes first. Anvil's GPU software is a separate module tree, and without it the
  CUDA builds of OpenMPI are invisible. Then load, in this order: `gcc/13.3.0 cuda/12.6.1 openmpi/4.1.6-cu12.6.1
  openblas/0.3.27 fftw/3.3.10 gsl/2.7`. OpenMPI and OpenBLAS appear only after `gcc/13.3.0` is loaded. Pair the
  `-cu12.6.1` OpenMPI with `cuda/12.6.1`, not with another CUDA version.
- Anvil has no MKL under any name. Use `-D EnableMKL=no -D BLA_VENDOR=OpenBLAS`, and don't copy MKL settings
  from Bridges.
- The GPUs are A100s: `CUDAARCHS=80`, `-D CUDA_ARCH=compute_80 -D CUDA_CODE=sm_80` (Bridges used 70).
  *Note (Perlmutter session, 2026-11-05, from the source, not run on Anvil):* `jdftx/CMakeLists.txt` at `52548a96` no
  longer reads `CUDA_ARCH` or `CUDA_CODE` (they were removed in b202b5f5), so `CUDAARCHS=80` alone sets the targets.
  Check `CMakeCache.txt` for `CMAKE_CUDA_ARCHITECTURES` and cmake.log for "Manually-specified variables were not used".
- Login nodes have the CUDA toolkit but only a stub driver. Compiling works there; running `jdftx_gpu` doesn't.

Build: `source anvil-env.sh`, then run `bash ../run-cmake-gpu.sh && make -j16` from inside `build-gpu/`.
- Source `anvil-env.sh`; don't execute it. The `.cu` targets find GSL headers only through `CPATH` from the gsl
  module, while the C++ targets get them from CMake. `run-cmake-gpu.sh` loads the same modules, but they are
  unloaded when its subshell exits. `make` then fails with `gsl/gsl_integration.h: No such file or directory` on
  `Coulomb.cu`/`BlasExtra.cu` while every `.cpp` file compiles.
- `run-cmake-gpu.sh` also sets `CMAKE_CUDA_HOST_COMPILER="$(which g++)"` (otherwise nvcc can fall back to the
  system gcc 8) and passes explicit GSL and FFTW `-I` flags in `CMAKE_CUDA_FLAGS`. Keep both.
- A changed CUDA host compiler does not take effect in an existing CMake cache. After any toolchain change,
  `rm -rf build-gpu` and reconfigure.

Running:
- Every job script must `source anvil-env.sh`. The binary's RPATH covers gcc and OpenMPI but not OpenBLAS, FFTW, GSL
  or the CUDA libraries. Without the modules, `ldd` reports them as "not found".
- Launch with `mpirun -np N <path>/jdftx_gpu`, as `asubmit.sh` does. A bare `srun` fails at `MPI_Init` with
  "OPAL ERROR: Unreachable in ext3x_client.c". This OpenMPI was built `--without-pmi` against PMIx 5.0.3, while
  Slurm offers only `pmi2` and `pmix_v2` (`srun --mpi=list`). Don't "simplify" the launch to `srun`.
- Allocations use the `-gpu` account suffix: `-A chm260113-gpu`. The test partition is `gpu-debug`.
- Thread count: the binary reads `-c`, then `SLURM_CPUS_PER_TASK`, then `OMP_NUM_THREADS`. With none of these set,
  it splits the node's cores among its ranks (`core/Util.cpp`), so set `--cpus-per-task`. It does not read
  `JDFTX_NUM_PROCS` in either capitalization: the `JDFTx_NUM_PROCS=1` in `asubmit.sh` did nothing, and gold_sp
  ran 2 ranks × 64 threads.
- `MPICH_GPU_SUPPORT_ENABLED` is an MPICH/Cray variable and does nothing under OpenMPI.
- `build-gpu` predates `544d0e78`, so it ignores `JDFTX_GPU_SYNC_MPI`. It is also built without `CudaAwareMPI`,
  which the race described above requires. Pull `544d0e78` or later before rebuilding with `CudaAwareMPI=yes`.

**Anvil state and job-launch path (Anvil session, 2026-11-05; read from files and Slurm, nothing run):**
- Builds in the group dir: `build-gpu/` (2026-09-21, the `52548a96` build above) and `build-gpu-cur/` (2026-10-22). The
  shared `jdftx-git` is now at upstream `e305ab5d`, which contains `544d0e78`. Both builds have `CudaAwareMPI=OFF`,
  `CMAKE_CUDA_ARCHITECTURES=80` and profiling on. **Both have an empty `CMAKE_BUILD_TYPE`**, and `flags.make` shows
  `CXX_FLAGS = -Wall -Wno-unused-result -ftemplate-depth-512 -DGPU_ENABLED` with no `-O`. Host code is therefore built at
  gcc's default -O0, which confirms the mbook2019 pitfall on Anvil. Add `-D CMAKE_BUILD_TYPE=Release` to the next Anvil build.
- Production `$JDFTx_GPU` comes from `~/.bashrc_export` (sourced by `~/.bashrc`) and includes the launcher
  (`mpirun -np 2 <build>/jdftx_gpu`; the build it names: "Production build" above). `sbatch` freezes it at submission.
- Job scripts (`anvil_submit.sh` in each calc dir: partition `gpu`, `--ntasks=2 --gpus-per-node=2`, 1 h) source
  `anvil-env.sh` and then run `python /home/x-brich/perlstuff/opt4.py`, **both read at job start**. `opt4.py` sets
  `use_srun=False` when the work dir contains `anvil`, and `get_exe_cmd` returns `$JDFTx_GPU` as it is. A resolver in
  `~/perlstuff/helpers/calc_helpers.py` would therefore reach jobs that are already queued. On Anvil the adopt key is the
  whole frozen string, launcher included. It also means **every `git pull` in `~/perlstuff` changes the code that all
  pending jobs will run**. `~/perlstuff` has been at `1fb5533` (resolver included) since 2026-11-05. The resolver is live
  on Anvil but changes nothing until a prod root exists: there is no `~/jdftx_prod`, no
  `JDFTX_PROD_ROOT`/`JDFTx_GPU_CHANNEL`, and no `jdftx_build` file in any pending job's dir, and a mock run before the
  pull gave a byte-identical launch string (the checks made before each pull: `CLAUDE_log.md`).
- **Where Anvil builds live (user, 2026-11-05):** all JDFTx builds go in the group projects Software directory,
  `/anvil/projects/x-chm260113/Software/JDFTx/`, as new versioned dirs next to `build-gpu`/`build-gpu-cur` (never
  rebuild into or repoint an existing one). The prod root (channels, adopt, HISTORY) will also live there, as
  `.../Software/JDFTx/prod` set through `JDFTX_PROD_ROOT`. The user agreed on 2026-11-05 but asked that it is not created
  yet. **User rule (2026-11-05):** the user is the only Anvil user in the group for now, but others will join. The channels
  will switch every group member's jobs, so production must never be switched to an experimental build before it has
  been tested and verified. The group dir's `README.md` states this, defines "verified" (3 checks), and requires each
  build's `STATUS` file to say `status=verified` with a test record before a production channel points at it. A future
  `jdftx-promote` on Anvil must enforce that (refuse without `status=verified`).
- **Versioned builds on Anvil** (Anvil session, 2026-11-05): driver `.../Software/JDFTx/build-versioned.sh <full SHA> [tag]`.
  It makes a shallow source checkout `src-<tag>-<short>/` from the fork, refuses existing dirs, and runs the
  `run-cmake-gpu.sh` options plus `CMAKE_BUILD_TYPE=Release` (it drops the unused `CUDA_ARCH`/`CUDA_CODE`). It writes
  `run_env.sh`, `BUILD_INFO` and `STATUS=unverified`. `run_env.sh` prepends only the module `/apps/...` PATH entries to
  the caller's PATH, because a full snapshot leaked the builder's conda env and `~/bin`, and it sets the full module
  `LD_LIBRARY_PATH` and `JDFTX_GPU_SYNC_MPI=1`.
  Builds made with it: **`build-gpu-eff-4fe71c77`** (fork `efficiency_testing` 4fe71c77, the same code as tip 6a74e4e2
  and as Perlmutter's channels; Release, sm_80, CudaAwareMPI OFF, default flavor) and `build-gpu-projv2-b1829b81`
  (production, above). `build-gpu-eff-4fe71c77` was marked `status=verified` on 2026-11-06 with the user's OK after
  gpu-debug job 21984568 (scope: the 54-55-atom NO3_ads_gen class) and was production from 2026-11-10 to 11-16. Against
  `build-gpu` at equal np on the 55-atom VN4 production slab: final ΔG 3e-12 Ha, 1.22× per ElecMinimize iteration, D3
  27× per call, run 23% shorter. Write-up: `/anvil/scratch/x-brich/claude_scratch/build_tests/eff-4fe71c77/RESULTS.md`;
  the full check list: `CLAUDE_log.md`. The Anvil GPUs are A100-SXM4-40GB (from `out` files), and production jobs run
  2 ranks × 64 threads.
- **Anvil scheduler (Anvil session, 2026-11-05; Slurm 26.05.4, read from config/sacct/sprio, nothing changed):**
  - `gpu` and `gpu-debug` share nodes g[000-004,006-015] and have the same PriorityTier/JobFactor, so debug jobs get no
    priority boost. QOS `part-gpu`: MaxWall 2 days, MaxTRESPU gres/gpu=12. QOS `part-gpu-debug`: MaxWall 30 min,
    MaxJobsPU 1, MaxSubmitPU 2.
  - Priority is age only: Age weight 20000 (PriorityMaxAge 7 days), FairShare 0, Partition 750, QOS 500, JobSize 500.
    **Only 4 pending jobs per ACCOUNT accrue age at a time**: `scontrol show assoc_mgr flags=qos qos=gpu` shows
    `MaxJobsAccruePA=4` on job QOS `gpu`, which `gpu-debug` jobs also run under (the limit doesn't appear in the
    `sacctmgr` qos/assoc output). So all chm260113-gpu members (x-sgerits is also in the account) share 4 accrue slots,
    and pending `gpu` jobs keep a debug job from accruing. As on Perlmutter, queueing deeper than a few jobs gains no
    priority.
  - `bf_max_job_assoc=50`: backfill tests at most 50 of a user's jobs, in priority order. With 50 or more of the user's
    own older jobs pending, a new debug job is never tested. Evidence: the earlier debug jobs, with no older jobs of
    the user pending, waited 0.8-26 h. Debug job 21591351 waited 13.7 days with 158 older jobs pending; that count fell
    below 50 on 11-03 21:20 and the job started 36 h later.
  - User's `gpu` jobs started since 2026-10-22: 124, median wait 274 h, median run 1.00 h. Since 10-01, 184 of 276 that
    ended hit TIMEOUT (1 h or 2 h limits). Users can only lower a pending job's time limit, so a longer walltime needs a
    resubmission.
  - Full pending-queue snapshot: `/anvil/scratch/x-brich/claude_scratch/queue_logs/pending_2026-11-05.tsv`.
- Node types (`sinfo`, 2026-11-05): partitions `gpu`/`gpu-debug` have 16 nodes with 4x A100. Partition `ai` has 21 nodes
  with 4x H100 (feature `H100`, QoS `part-ai`). The user's only association is `chm260113-gpu` on partition `gpu`, so H100
  access is unconfirmed.

### Alpine (CU Boulder CURC)

Set up 2026-11-19 by a Mac session driving Alpine over SSH. Everything here was seen on Alpine that day. Handoff with job
ids and next steps: `/projects/beri9208/jdftx_builds/HANDOFF.md` (copy on the Mac: `~/Desktop/jdftx_hold/alpine_builds/`).
- **Access:** no SSH-key login (IdentiKey password + Duo). From the Mac, `ssh alpine` with ControlMaster: the user logs in
  once and later commands reuse the connection. The Alpine clone uses https with no credentials, so **push claude-md
  edits from another clone** (e.g. the Mac's `~/vs/jdftx`). CURC forbids VS Code / long processes on login nodes.
- **Source:** `/home/beri9208/Public/jdftx`: blobless clone of the fork, `proj_efficiency_v2` at `b1829b81`, claude-md
  setup done. `/home` has a 2 GB quota (~143 MB free after the clone), so builds and runs go in `/projects/beri9208` (250 GB).
- **Builds** in `/projects/beri9208/jdftx_builds/`: driver `build-versioned.sh <cpu|gpu|gpu-managed> <commit> [tag]`
  (refuses an existing dir or a dirty/mismatched source; writes `run_env.sh`, `BUILD_INFO`, `STATUS=unverified`), tests
  `test-build.sh <build> [gpu]` (ctest), Slurm logs in `logs/`. Builds: `build-{cpu,gpu,gpu-managed}-v2-b1829b81`.
- **Stack** (modules load only on compute/compile nodes, not login nodes): `cmake/3.27.7 gcc/11.2.0 openmpi/4.1.1
  mkl/2022.0.2 gsl/2.7`, plus `cuda/12.1.1` (the newest CUDA module; the managed flavor needs 12.x anyway). Release, MKL
  sequential (`ThreadedBLAS=no`) for BLAS/LAPACK/FFT, MKL ScaLAPACK, profiling on, no LibXC, no HDF5. GPU:
  `CMAKE_CUDA_ARCHITECTURES="80-real;89-real;90"` (A100, L40, H200; compute_90 PTX for the sm_120 RTX Pro 6000 nodes,
  untested), cuSolver, pinned host memory, CudaAwareMPI off; gpu-managed adds `CudaManagedMemory=yes`.
- **Gotchas:** (1) `openmpi/4.1.1` is **not CUDA-aware** (`mpi_built_with_cuda_support:value:false`), so `CudaAwareMPI` must
  stay off. The old `/projects/musgravc/data/beri9208/jdftx_compile/build-gpu3` had it on, and the old builds there also
  had an empty `CMAKE_BUILD_TYPE` (-O0). (2) `libxc/5.2.2` under `gcc/11.2.0` points `CURC_LIBXC_ROOT` at a nonexistent
  `.../gcc/11.2.0`. (3) The CMakeLists sets `CMAKE_CUDA_FLAGS` from `CUDA_NVCC_FLAGS`, so extra nvcc flags go in
  `CUDA_NVCC_FLAGS`; `CPATH` has only MKL's include dir, so GSL's is passed there. (4) GPU partitions reject jobs without `--nodes`.
- **Slurm:** account `ucb-general`. Compile `-p acompile --qos=compile` (8 CPUs per user in total, 12 h, EPYC 7543). CPU
  test `-p acpu --qos=cpu-testing` (16 CPUs, 1 h, 1 running job). GPU test `-p aa100 --qos=gpu-testing -N 1
  --gres=gpu:a100_3g.20gb:1` (a 20 GB MIG slice, 1 h). MPI launch `srun --mpi=pmi2` (MpiDefault none; OpenMPI built with
  Slurm PMI). `acpu` mixes Milan and Genoa nodes, so no `CompileNative`.
- **Results (2026-11-19): all three builds pass ctest 11/11 (47 checks)**; each build's `STATUS` says `status=tested`
  with the job id. All are `-O3 -DNDEBUG`, with 0 `not found` in `ldd` from `env -i` and their own `libjdftx*.so`.
  - Build and ctest timings, job ids and the `cuobjdump` check: `CLAUDE_log.md`. The `checkpoint` test's direct
    (singleton) `jdftx` start inside a batch job works, and managed memory works on a MIG slice.
  - Not tested yet: GPU at np>1 (CudaAwareMPI is off, so the MPI race above cannot occur), full GPUs, L40/H200/RTX Pro 6000
    nodes, and any production-size system or timing.
  - Alpine, 2026-11-20: the GPU build also passes ctest 11/11 on an H200 MIG slice (`-p ah200 --gres=gpu:h200_2g.35gb:1`,
    job 36059789, 192 s, `NVIDIA H200 NVL MIG 2g.35gb`), and a production NO3_ads_gen MNC slab ran on that slice
    (timing and memory: `efficiency_notes.md` on `efficiency_testing`, "Alpine H200 MIG slice"). Read a slice's memory
    from nvidia-smi's MIG table; `nvidia-smi -q -d MEMORY` and the GPU rows count the whole card.
- **CPU build FFTs are single-threaded** (Alpine, 2026-11-21). With MKL sequential (`ThreadedBLAS=no`, the stack above),
  MKL provides the FFTs (`MKL_PROVIDES_FFT`) and ignores `fftw_plan_with_nthreads` (`core/GridInfo.cpp:292`), so every
  whole-grid FFT runs on one thread; only JDFTx's own per-band threading is parallel. Seen on the solvated H2O of
  NO3_ads_gen (180^3 box, 2 ranks x 8 threads, `acpu`): 7.3 s per vacuum electronic step, ~75 s per step with the
  LinearPCM fluid on (steps 1-12; first written as ~100 s), ~30% CPU use; the same run takes 55 s in total on an A100
  MIG slice. GPU builds use cuFFT and are unaffected.
  - Fixed the same day: `build-cpu-v2thr-b1829b81` (`ThreadedBLAS=yes`, mkl_gnu_thread; `build-versioned.sh` takes
    `THREADED_BLAS=yes`) is on Alpine's `cpu` channel. **Set `OMP_WAIT_POLICY=PASSIVE`** with threaded MKL (the
    driver writes it into `run_env.sh`): with libgomp's default spin-waiting, idle MKL threads take the cores JDFTx's
    own threads need next. ctest, same node, 4 ranks x 4 threads: sequential 427 s, threaded + spinning 496 s (small
    tests +26-51%), threaded + passive 387 s. The H2O above: 18.4 min spinning, 18.0 min passive (vacuum step 5.2 s,
    solvated ~45 s, 55% CPU use), identical energies. JDFTx sets MKL to 1 thread inside its own threaded loops
    (`core/Thread.cpp:51-58`). Other machines with MKL builds may have the same single-threaded-FFT problem; not checked.
- **perlStuff on Alpine** (2026-11-21): `~/perlStuff` at perlStuff master `1fb5533`, build channels in `~/jdftx_prod`
  like Perlmutter's (`default`, `managed`, `cpu` -> the three b1829b81 builds; `adopt` maps the channel paths), so
  `get_exe_cmd` resolves the build at job start and launches `. <build>/run_env.sh && srun <exe>`. Job scripts must
  export `SLURM_MPI_TYPE=pmi2` and `SRUN_CPUS_PER_TASK=$SLURM_CPUS_PER_TASK`, because that plain `srun` gets neither
  from Alpine's Slurm. `opt4.py` end-to-end on the GPU channel reproduced the Perlmutter H2O energy (+5.2 µeV, the D3
  C6 fix) and its DDEC6 charges (6e-6 e). Details: the handoff, section "perlStuff on Alpine".
- **MKL on Alpine's AMD CPUs, and what (not) to do about it** (Alpine, 2026-11-21, EPYC 7713P, short copy of a
  NO3_ads_gen MNC slab: 18 states, 125 bands, fftbox 108 x 108 x 196, CANDLE; JDFTx PROFILER totals; `efficiency_notes.md`
  "Alpine CPU: MKL on AMD"). `MKL_VERBOSE=1` shows MKL 2022.0.2 takes its generic "Intel(R) Architecture processors"
  path, not AVX2, on AMD. **Do not force the AVX2 path** with an LD_PRELOADed `mkl_serv_intel_cpu_true() { return 1; }`:
  the run died in the first LCAO diagonalize ("Relative hermiticity error of 1.06e-03"), i.e. wrong matrix products.
  Nothing else beat the threaded-MKL build either: FFTW 3.3.10 (AVX2, threads) for the FFTs with MKL BLAS (`ForceFFTW`)
  ran equally fast (691 vs 690 s, energy within 1e-12 Ha), Zen OpenBLAS 0.3.20 + FFTW was 2.9x slower (zgemm-heavy
  `Y1^Y2` 124 vs 27 s; but small matrix calls blew up, `matrix::diagonalize` 241 vs 0.5 s, so that set-up was broken,
  not a verdict on OpenBLAS: SMAL's OpenBLAS build is as cheap per core), and `-march=znver3` gave no measurable gain (Release flags are plain `-O3`: `CompileNative` is off).
  Same-job reruns of one build drifted 25% on shared nodes, so do not trust single A/B runs below ~20%.
- **Layout for an MNC slab on Alpine CPU** (2026-11-21, opt4.py, 11 layouts, NO3_ads_gen
  `anl/alpine_cpu_layouts`): 9 ranks x 2 threads. All layouts of 9-18 cores with <= 2 threads per rank cost the same
  core-hours within noise; 4+ threads per rank or 18 x 2 cost 30-90% more (grid and fluid work repeats in every rank).
  Job settings (2026-11-22): `-t 24:00:00` (a killed opt restarts from LCAO) and, for one-node jobs,
  `OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader` (the default UCX pml warned "VM_UNMAP ... may cause data corruption").
- **Upstream 77f17c04 CPU build and SG15 solvated runs on CPU** (Alpine, 2026-12-11, crawfish benchmark; record
  `~/vs/research/crawfish/anl/pseudo_type_comparison/mol_benchmark/phase0/alpine/README.md`, handoff section
  "crawfish pseudopotential benchmark"; the numbers: `CLAUDE_log.md`). `build-cpu-v2thr-upstream-77f17c04` (threaded
  MKL, as the `cpu` channel's build; not promoted) dumps `AOmatrices`. Against SMAL's OpenBLAS + FFTW build of the same
  commit on the same state, expect library-level roundoff across machines, not bit identity. Profiling builds print
  PROFILER / MEMUSAGE lines after `Done!`, so check `^Done!` anywhere, not the last line. Solvated SG15 40/240 (CANDLE,
  270^3 grid, H2O) with b1829b81 on 12 CPU threads took 38.2 GiB MaxRSS and 108-403 s per solvated electronic
  iteration, so large solvated grids are likely cheaper on GPU (untested at this cutoff).
- *Checked 2026-12-29 (Mac session over ssh):* the channels `default`, `managed` and `cpu` point at
  `build-gpu-v2-b1829b81`, `build-gpu-managed-v2-b1829b81` and `build-cpu-v2thr-b1829b81`. The A/B builds of 2026-11-21
  are still in `/projects/beri9208/jdftx_builds/` (`build-cpu-v2-b1829b81`, the sequential one, and
  `build-cpu-{v2oblas,v2thrfftw,v2thrzen3}-b1829b81`), with `build-cpu-v2thr-upstream-77f17c04`.

### SMAL (ex-mbook2019; Ben's home CPU server: 2019 MacBook Pro 16", Ubuntu 26.04)

Verified 2026-11-05 by the Claude session on that machine; its system log is `~/SERVER_NOTES.md` there. Intel i9-9880H (8 cores /
16 threads, AVX2), 64 GB, no GPU. CPU package power capped at 45 W (sustained ~3.0 GHz, no thermal throttling). Single-node Slurm
25.11 (partition `main`, `SLURM_HINT=nomultithread` in `~/.bashrc`, cgroup core/memory limits), OpenMPI 5.0.10 with external PMIx:
`srun` launches MPI directly (`MpiDefault=pmix`).
The machine was renamed from mbook2019 to SMAL on 2026-11-14 (hostname `smal`, Slurm cluster and node `smal`, Tailscale
`smal`); notes dated before that say mbook2019, and the paths are unchanged.
- **Builds.** Production since 2026-11-14 is fork `proj_efficiency_v2` `b1829b81`:
  `~/software/jdftx-fork/build-proj_efficiency_v2-b1829b81`, built from a git worktree
  (`~/software/jdftx-fork/src-proj_efficiency_v2`, local branch `proj_efficiency_v2`). `~/software/jdftx-fork/prod` is a
  symlink to the production build; `jdftx` on PATH, the job template, `run-tests.sh` and `~/envs/build-pyjdftx.sh`
  default to it, so a future switch is one `ln -sfn`. Binaries keep an absolute RUNPATH to their own build dir, so build
  dirs must not be moved or renamed. Kept beside it: `~/software/jdftx-fork/build` = fork `efficiency_testing`
  `4839c10f` (source in `src/`, with the CLAUDE.md protocol set up; the rollback) and `~/software/jdftx` = upstream
  `b3c54e1d` (for A/B: `JDFTX=~/software/jdftx/build/jdftx sbatch ...`). **4839c10f does not contain the D3
  heteronuclear C6 fix `b758dd5c`; `b1829b81` does.** All three have the same CMake cache (compared option by option).
  Ubuntu packages: gcc 15.2, CMake 4.2.3, OpenBLAS 0.3.32 (pthreads), FFTW 3.3.10, GSL 2.8, LibXC 5.2.3. No
  CompileNative (more nodes may be added).
  ```bash
  cmake -D CMAKE_BUILD_TYPE=Release -D EnableLibXC=yes -D CBLAS_LIBRARY=/usr/lib/x86_64-linux-gnu/libopenblas.so ../src/jdftx
  srun -n 1 -c 16 --hint=multithread make -j16      # 72 s
  ```
  ctest 11/11 (47 checks) for every build, threads-only (`-n 1 -c 8`) and MPI (`JDFTX_LAUNCH="srun -n %d -c 2"`).
  On 2026-11-14 pyjdftx in the `dft` env still linked 4839c10f, until `~/envs/build-pyjdftx.sh` is re-run (the Claude
  session there was not allowed to run it; the user runs it). `CudaManagedMemory` builds make no sense here: everything
  it changes is behind `GPU_ENABLED`, and the machine has no NVIDIA GPU.
- **Two CMake pitfalls seen here:** (1) no build type means no `-O` (see the note under the Perlmutter recipe); (2) FindCBLAS picks
  `libgslcblas` (GSL's reference CBLAS) ahead of OpenBLAS. `CBLAS_LIBRARY` fixes it; checked with `LD_BIND_NOW=1 LD_DEBUG=bindings`
  that `cblas_zgemm` then binds to libopenblas.
- Binaries link with `RUNPATH` (Ubuntu's default), so an `LD_LIBRARY_PATH` would override the build's own `libjdftx.so`. None is set here.
- **Running:** always `OPENBLAS_NUM_THREADS=1`. JDFTx threads itself; with OpenBLAS threads = `-c`, one process ran 22 threads on 8 cores
  and was 25-36% slower. **MPI over states beats threads here** (bulk Si, PBE, GBRV, 8x8x8 k = 29 states, electronic-SCF, all 8 cores:
  1x8 23.1 s, 2x4 6.8 s, 4x2 4.5 s, 8x1 3.6 s). Job template `~/slurm-tests/jdftx-job-template.sh` (default `-n 4 -c 2`; `-n 1 -c 8`
  for one Gamma-only system or molecule). **Several molecules: run them side by side** (2 x `-c 4` gave 1.24x the throughput of
  1 x `-c 8` on solvated glycinate, 2026-11-06). Memory sets the limit: ~12.6 GB per solvated 20 Å box, ~3.8 GB gas phase.
- **A/B results** (tables and set-up: `CLAUDE_log.md`; inputs and scripts in `~/software/jdftx-fork/bench/`; details in
  `efficiency_notes.md`, "mbook2019 CPU A/B"). `efficiency_testing` 4839c10f against upstream b3c54e1d (2026-11-05):
  −25% / −13% per ElecMinimize iteration (bulk Si / 12-atom Pt slab) and D3 ~950x per call, with identical energies and
  iteration counts. `b1829b81` against 4839c10f (2026-11-14): identical energies and iteration counts, time per
  iteration within 1-2%. `efficiency_notes.md` also has "SMAL (ex-mbook2019) on a production MNC slab vs 4 A100s
  (2026-11-19)".
- **Molecule thread scaling** (2026-11-06, solvated glycinate in a 20 Å box, details in `efficiency_notes.md`, "mbook2019: thread
  scaling on a solvated molecule"): 8 threads = 2.6x one thread. Causes: the 45 W cap (one core ~4.2 GHz, eight ~2.9 GHz),
  17-19% thermal throttling at 8 threads, and memory bandwidth (solvated cycles are ~11x slower than the M5 Pro, gas ~4x).
  The ~160 M minor page faults per solvated SCF cycle (15-20% of CPU time in the kernel) are fixed by
  `GLIBC_TUNABLES=glibc.malloc.hugetlb=1:glibc.malloc.mmap_threshold=67108864` (per process, glibc >= 2.35, no system change):
  **−19% (gas) / −21% (solvated) per cycle**, identical energies, and far less thermal throttling (2026-11-07; details in
  `efficiency_notes.md`, "mbook2019: page faults"). Both job templates here export it. *Suggestion for Perlmutter/Anvil agents
  (not verified there): try it in a CPU job and compare `sys` time / minor faults with `/usr/bin/time -v`.*
- **Python:** conda env `dft` (Miniforge, conda-forge, no compilers/MPI in the env) with `benrich37/pymatgen-core@misc_fixes` installed
  editable from `~/software/pymatgen-core`. 2026-11-05: its `tests/io/jdftx` gave 390 passed and 1 tolerance-only failure (exact-0 compare at
  `atol=0`, see `~/envs/pymatgen-jdftx-issues.md` there).
- **pyjdftx** (`jdftx/opt/pyjdftx`, built 2026-11-06 against the fork build `4839c10f`; script `~/envs/build-pyjdftx.sh` there, 7 s).
  No env changes beyond pure-Python build tools: conda-forge `scikit-build-core` + `pybind11`; `mpi4py` pip-built from source against the
  system OpenMPI (`pip install --no-binary mpi4py mpi4py`; conda-forge's mpi4py would pull conda's own OpenMPI). Then
  `pip install --no-build-isolation -C cmake.define.CMAKE_CXX_COMPILER=/usr/bin/mpicxx -C cmake.define.JDFTX_LIBRARY=<build>/libjdftx.so
  -C cmake.define.CMAKE_INSTALL_RPATH='$ORIGIN/../../..;<build>' <src>/jdftx/opt/pyjdftx` from a shell with the env active and the
  system cmake. The `$ORIGIN/../../..` entry (the env's lib) matters: without it, `import pyjdftx` before numpy loads the OS libstdc++
  (older than conda's), so later conda C++ modules get the older one. Re-run the script after every rebuild of the JDFTx build.
  Results (Si, 29 states, electronic-SCF): `pyjdftx.run(input)` = CLI to 2e-14 Ha at 1x8 and 4x2; ASE calculator = CLI to 2e-13 Ha.
  - *pyjdftx log bug (all machines; found here 2026-11-06, source not changed):* `initialize(comm, commAll, log, False)` opens `log`
    with "w" on **every** rank, so a rank that gets there late truncates what rank 0 already wrote (NUL bytes at the top of the log;
    the energies are unaffected). The CLI is safe because `-o` opens with "a". Workaround: pass `os.devnull` on ranks other than 0.
    *Note (Anvil, 2026-11-06):* only without `-d`. `core/Util.cpp::initSystemCmdline` opens the `-o` file on every rank
    (no head check, at 4fe71c77 and in the 52548a96 build), with "w" under `-d`. On Anvil a `-d` run at np=2 (old build,
    `hno3_old_np2`) began with 66 NUL bytes, exactly the banner line. perlStuff calls `-i in -o out` without `-d`, so
    production is unaffected. Avoid `-d` with np>1, or expect a damaged header.
    Fix: open the file only on the head rank in `_pyjdftx.cpp::initialize`. **User (2026-11-06): known bug, not to be fixed for now.**
    Use the workaround in every multi-rank pyjdftx script, and don't patch `_pyjdftx.cpp`.
  - *Unexplained, here only (2026-11-06):* at 1x8 (one process, 8 threads) pyjdftx ran 18 s against the CLI's 23 s on
    the 2-atom Si cell; at 4x2 the two are the same, and on glycinate (gas and solvated) pyjdftx = CLI to <1%, so it
    only matters for tiny cells. What was ruled out: `CLAUDE_log.md`.

## Tests

Regression tests are ctest-driven bash harnesses in `jdftx/test/` (see `jdftx/test/README`):
```bash
cd build
make test                                         # all 11 tests
ctest -R vibrations --output-on-failure           # single test
make testresults                                  # print summary of previous runs
make testclean                                    # REQUIRED before rerunning: runs whose .out ends in "Done!" are skipped
JDFTX_LAUNCH="mpirun -n %d" make test             # MPI (%d -> nProcs from each test's sequence.sh)
JDFTX_LAUNCH="" JDFTX_SUFFIX="_gpu" make test     # GPU binaries
```
Per-test results are in `build/test/<name>/results` and `summary`. Each test directory has `*.in` files
(which include shared files via `${SRCDIR}/...`), `sequence.sh` (run order and nProcs) and
`checkResults.sh` (prints `nChecks`, then `obtained expected tolerance description` lines).
There is no linter or unit-test framework.

### Testing and benchmarking the van der Waals module (default method)

To test or time `VanDerWaals*` code, skip electronic minimization with these built-in options. Don't write drivers or
patch `run.cpp` for this.
- **Repeated calls: `lj-override` with D3.** With `lj-override`, setup sets `skipWfnsInit`, and `IonInfo::update` and
  `ionicEnergyAndGrad` return right after `pairPotentialsAndGrad`. The minimizers then skip all electronic work, and
  Ewald runs with zero charges. For D3/D3BJ the only other change is the cutoff (`rCut = ljOverride` instead of 200 bohr
  in `VanDerWaalsD3::energyAndGrad`), so pass `lj-override 105.83544` (= 200 bohr) to reproduce production D3 (checked: energy matches a normal run to 6e-12 Ha).
  Add `elec-cutoff 5` (grids and basis are still set up), then `ionic-minimize nIterations N` (forces),
  `lattice-minimize` (adds stress) or `ionic-dynamics` (a fixed number of steps). Each ionic step calls vdW twice:
  energy in `update`, then forces in `ionicEnergyAndGrad`. **Not for D2:** `lj-override` replaces D2 with a
  Lennard-Jones potential.
- **One call: dry run `jdftx -n`.** `Everything::setup()` runs `iInfo.update()`, which evaluates vdW once (energy and
  forces, no stress). This works for D2 too.
- Timing: build with `-D EnableProfiling=yes` and read `PROFILER: VanDerWaalsD3::energyAndGrad` (or `...D2...`), which
  counts only the vdW routine.

## Running

`jdftx -i in -o out` (`-c N` threads, `-n` dry run: parse and initialize only, `-t` prints every command's
documentation and syntax). **`-o` appends to an existing output file** unless `-d`/`--no-append` is given.
Inputs are command files; `$VAR` in filenames expands per dumped variable (`dump-name`).
Internal units are atomic (Hartree, bohr); see `core/Units.h`.

## Architecture (big picture)

- **`Everything`** (`electronic/Everything.h`) is the container for a whole calculation: `gInfo` (grid/FFT),
  `iInfo` (ions and species), `eInfo` (electronic states and fillings), `eVars` (wavefunctions, density,
  potentials), `coulomb`, `symm`, `dump`, fluid solver, `vibrations`, control parameters. Commands write into
  it, `Everything::setup()` initializes it, and `electronic/run.cpp::run()` chooses the driver:
  dry run → vibrations (bypasses ionic minimization) → perturbation solver → lattice/ionic/electronic minimize.
- **Commands** (`commands/*.cpp`) register themselves: each is a `struct CommandX : public Command`
  with a file-scope instance, so there's no central list to edit. `format`/`comments` strings *are* the user
  documentation, shown by `jdftx -t` and in the Doxygen manual; keep them accurate when changing behavior.
  `process()` parses via `ParamList::get(...)` and rejects bad input by throwing `string("...")`.
  `printStatus()` must print a command line that reproduces the parsed state (it is echoed into every output file).
- **CPU/GPU dual implementation:** the numerical kernel for one element is an inline `__hostanddev__`
  `foo_calc(...)` in a `*_internal.h` header. It is looped over with `threadLaunch` in `foo()` (CPU, `.cpp`)
  and launched as a CUDA kernel in `foo_gpu()` (`.cu`). Callers use `callPref(foo)(..., x.dataPref())`,
  which resolves to `foo_gpu` in GPU builds (`core/BlasExtra.h`).
- **Memory:** `ManagedMemory` (`core/ManagedMemory.*`) owns all arrays (`ScalarField`, `ColumnBundle`,
  `matrix`, ...) and moves data between host and device on demand (`data()` vs `dataGpu()`/`dataPref()`).
  Allocations go through a cache (`JDFTX_CACHE_SIZE`), so `cudaFree` no longer provides implicit syncs.
  With `CudaAwareMPI`, MPI calls take device pointers via `dataMPI()`; GPU work must be finished before MPI
  reads the buffer (the `JDFTX_GPU_SYNC_MPI` env var in upstream, on by default in branch `gpu-sync-mpi-default`).
- **Parallelization:** pthreads within a process; MPI distributes electronic *states* (k-points × spins)
  over processes (`eInfo.qStart/qStop`, `eInfo.isMine(q)`), while real-space grids and fluid state are
  replicated on every process and combined with `allReduce`. Code after a reduction runs redundantly on all
  ranks, so every rank must make the same collective calls. The templated CG/L-BFGS minimizers in
  `core/Minimize*.h` call `sync()` on scalars for this reason. `die()` must be reached by all ranks;
  use `die_alone()` where that can't be guaranteed. Use `logPrintf` for output (only the head process logs).
- **Physics modules:** `electronic/` (Kohn-Sham DFT, pseudopotentials in `SpeciesInfo`, minimizers, `Dump`,
  `Vibrations`), `fluid/` (solvation hierarchy under `FluidSolver`: `PCM` → `LinearPCM`, `NonlinearPCM`, `SaLSA`,
  plus classical-DFT `FluidMixture`), `perturb/` (variational perturbation theory), `phonon/` and `wannier/`
  (extra executables and commands), `core/` (grids, FFT, Coulomb kernels incl. truncation and embedding, BLAS
  wrappers, minimizers).
- Developer overview with an architecture diagram: `jdftx/doc/devguide/DevGuide.dox`.

## Branch notes: vibrations checkpointing (`vib_chk`)

On `vib_chk`, `vibrations` saves each configuration's forces and dipole as `grad<i>`/`Pel<i>` (named via
`dump-name`) and **reads any of these files that already exist instead of recomputing them**. Options
`iConfiguration`/`nConfigurations` compute a range without analysis. When testing, always use a fresh
directory: stale files from an earlier build or input are silently reused, and `make testclean` does not
delete them.
*Mac, 2026-12-29 (git):* merged upstream as PR #450 (`b3c54e1d`, 2026-10-26), so every build from that commit on has it.

## Branch notes: atomic-orbital overlap and Hamiltonian dumps (`lowdin_dumps`)

Mac (arm64) sessions, 2026-11-13 to 2026-12-07; all tests CPU-only on the Mac, none on GPU. **Merged upstream as PR #462
(`77f17c04`, 2026-12-08)**; its base `proj_efficiency_v2` `b1829b81` went upstream as PR #461 (`3a385532`, 2026-11-19).
How the dump got its present form, with every check made on the way: `CLAUDE_log.md`, "lowdin_dumps".
- `dump <freq> AOmatrices` (branch tip `204b9f26`; any upstream build from `77f17c04` on) writes `aoOverlap` = ⟨φ|O|φ⟩
  (`dotO`) and `aoHamiltonian` = ⟨φ|H|φ⟩ through `eInfo.write`: complex128, one column-major nOrbitals×nOrbitals matrix
  per state, states in order, orbitals in BandProjections order and phase (no i^l). S and H are plain non-orthogonal
  AO-basis matrices: Löwdin (S^-1/2 H S^-1/2), Mulliken/LOBSTER-style (H c = ε S c) and projected-Wannier analyses all
  use the same two files. Files: `electronic/Dump.{h,cpp}`, `commands/dump.cpp`.
- The variable's earlier names are rejected at parsing and belong to builds of those commits: `Lowdin` (`98b5cd4b`),
  `AO` (`e81d53b0` to `0017864d`), `AtomicOverlap` + `AtomicHamiltonian` (`9b3e4f56`). File names and formats never
  changed. Inputs written for `9b3e4f56` builds (`dump End AtomicOverlap AtomicHamiltonian`, e.g. in research
  `crawfish/anl/`) need `AOmatrices` once their build is rebuilt from the merged code. `crawfish_all`'s
  `crystal-orbital` still expands to `AO`.
- H is built by swapping the atomic orbitals into `eVars.C[q]` around `ElecVars::applyHamiltonian`, as BandDavidson does
  (`0017864d`, 2026-11-16: Shankar prefers this route to the first version's static `subspaceHamiltonian`, so the user
  asked for the switch). So in a fixed-H run (`fix-electron-potential`) H contains the ACE exchange, which is only
  exact within the span of the bands (Si PBE0: up to 0.23 Eh), and the warning and the `dump` doc text say so; in
  total-energy runs H has no exact exchange. The line `iInfo.augmentDensityGridGrad(eVars.Vscloc);` before the state
  loop (`1d78ef13`) must stay. Without it `SpeciesInfo::E_nAug` can be stale (`calcDensity()` zeroes it, spatial-weight
  DOS overwrites it) and aoHamiltonian misses the ultrasoft augmentation term: by 2.8 Eh on fcc Ni (GBRV) with
  `dump Electronic AO` under `electronic-scf`, and with `dump End AO` after `dump Ionic FermiDensity`.
- Checked on the Mac (`~/Desktop/jdftx_hold/lowdin_dumps_tests/`: `run_tests.sh`, `compare.py`, `results.txt`, and the
  subdirectories `stale_aug/`, `reuse_cost/`, `merged_aomatrices/`): NH4+ in CANDLE (USPP, z-spin), fcc Ni with +U,
  fcc Ni vector-spin, Si with mgga-TPSS (SG15), at np 1 and 2. The `AOmatrices` code (tested 2026-12-07, the day it was
  committed as `204b9f26`) reproduces the 2026-11-13 reference dumps within 3.4e-14, except Ni vector-spin H at np=2
  (6e-3: the upstream XC bug below). The files are byte-compatible with the earlier crawfish patch
  (`~/Desktop/desktop backup/jdftx_crawfish_edits`, `band-projection-params ... aoMatrices`), which lacked +U and
  meta-GGA.
- Band-sum convergence, i.e. what crawfish can expect from these files (Mac, 2026-11-13/14;
  `lowdin_dumps_tests/band_convergence/`, `band_series/`, `band_series/e20/`). With elec-n-bands = nbasis, ortho band
  sums equal I and S^-1/2 H S^-1/2 to the 7-decimal BandProjections floor (≤3e-7), and crawfish's band-space bond ICOHP
  reaches the exact-Löwdin value. Non-ortho band sums converge to S and H only for norm-conserving pseudopotentials;
  for USPP they stop 0.03-0.25 away, because non-ortho projections use the single-centre `OpsiRadial`. The bands needed
  are set by the absolute band count (the energy window above the orbitals), not by the fraction of nbasis: N2 ICOHP is
  at 0.76-0.79 of exact with 8-80 bands, and −1.157 against the exact −1.169 at 89 bands (10 Ha). Empty states must be
  converged (`converge-empty-states yes` with `elec-eigen-algo CG`); without that they were 0.01-0.03 Eh RMS off.
  Separate upstream crash seen there (also at `bea9f45f`): `basis single` aborts at exit with a double free in
  `Basis::~Basis`, even for a dry run.
- **Upstream bug found (Mac, 2026-11-13, present in upstream `bea9f45f`): noncollinear GGA with MPI np>1 gives a
  rank-dependent XC potential.** In `ExCorr.cpp`'s gradient propagation, `spinDiagonalizeGrad(..., dataPref(E_n), ...)`
  is called inside the MPI-split loop over gradient directions and adds into `E_n` after `E_n` was all-reduced, so each
  rank misses the other ranks' directions. Fcc Ni vector-spin (PBE), same state: density equal to 1e-15, Vscloc np1 vs
  np2/np3 off by 3.3e-3 (np2 = np3), eigenvalues by 1e-3 Eh. A test fix that accumulates that term separately and
  reduces it gives np1 = np2 = np3 to 1e-13, and np1 is unchanged. Patch and check script:
  `lowdin_dumps_tests/xc_noncollinear_mpi_fix.patch`, `ni_vspin_mpi_check.sh`. Collinear (z-spin, unpolarized) runs
  never take this path. The fix goes in its own PR: branch `xc_noncollinear_mpi_fix` = upstream `bea9f45f` (created
  2026-11-13, no commits yet, not pushed). The work is handed off in
  `~/Desktop/jdftx_hold/xc_noncollinear_mpi_fix/HANDOFF.md` (Mac).
  *Mac, 2026-12-29 (git):* the branch still has no commits, and upstream `ExCorr.cpp` has not changed from `bea9f45f`
  through `34880607`, so the bug is still upstream.

## Branch notes: electronic minimizer efficiency (`efficiency_testing`)

Rationale, tests and A/B timings are in `efficiency_notes.md` on that branch (patches in `efficiency_patches/`).
Merged with upstream through b3c54e1d (2026-10-26). Code changes: projection reuse (below; ctest 11/11 on CPU and
GPU, upstream merge checks in `efficiency_notes.md`) and the DFT-D3 pair-sum rewrite `a37d055f` (2026-10-28; see
"DFT-D3 speedup" below). `efficiency_notes.md` also has a 2026-10-28 survey of further candidates (`nAugmentGrad_gpu`
launch overhead, skipping the XC MPI split on GPU, batched FFTs, Cholesky step irreversibility); none are in the code yet.
*Mac, 2026-12-29 (git):* the branch's code tip `4fe71c77` is what Perlmutter's channels run. Upstream took both changes
in reworked form, not as these commits: the D3 speedup as PR #459 (`bea9f45f`, 2026-11-08, from `VdW_efficiency`) after
the C6 fix PR #458 (`62a5924c`), and projection reuse as PR #461 (`3a385532`, 2026-11-19, from `proj_efficiency_v2`
`b1829b81`, where the projections are cached in `ColumnBundle`; upstream has no `ElecVars::VdagC`). `4fe71c77` does not
contain the C6 fix `b758dd5c`; `b1829b81` and `3a385532` do.
- **Projection reuse** (`bd608a26`): with ultrasoft psps, O(C) = C·detR + V·Q·(V^C), and V^C products
  (nProj×nBands×nbasis) dominate an ElecMinimize iteration because nProj > nBands. `ElecVars::VdagC[q]` must
  always hold the projections of the current `C[q]`: `dagO()` builds overlaps from cached projections,
  `applyHamiltonian(..., orthoGrad=true)` folds `-O(C)·Hsub` into `projectGrad`, and `ElecGradient::VdagC`
  (set in `ElecMinimizer::constrain`, propagated by `axpy`/`*=`, cleared by `init`/`randomize`) lets `step`
  update projections linearly via `orthonormalize(q, rot, projected=true)`. Code that modifies `C` must keep
  `VdagC` consistent or clear the direction's cached projections.
- **Löwdin orthonormalization** (`f047b9b0`): tested, no performance gain, **removed** (revert `5c09112b`).
  `orthoMatrix()` is Cholesky (non-symmetric); with per-band fillings it mixes occupied and empty states, so linmin's
  trial step plus step back is not reversible (jumps up to ~1e-2 Ha seen in a CPU test system). `invsqrt()` fixed that
  but needed more iterations on GPU. Recoverable from `git stash list`, the commit, or
  `efficiency_patches/not_adopted/02_lowdin_orthonormalize.patch`. `ElecVars::orthonormalize` uses Cholesky again.
- Profile with `-D EnableProfiling=yes` (per-function `PROFILER:` lines at the end of the output). Compare
  builds side by side at equal thread counts; iteration counts, not wall time, are the fair metric when runs
  share the CPU.
- **CPU A/B on mbook2019 (Intel i9, 2026-11-05):** −25% / −13% per ElecMinimize iteration (bulk Si / 12-atom Pt slab), D3 ~950x faster
  per call, identical energies and iteration counts. Table in "mbook2019" under Cluster builds; details in `efficiency_notes.md`.

#### GPU results (Perlmutter, 2026-10-24/25)

Full tables and discussion: "GPU results" in `efficiency_notes.md` on `efficiency_testing` (commit `f4466321`). The
builds, the layout, the A / B / C table and the next-step list as written then: `CLAUDE_log.md`. System: the production
Ni_B p07V slab (218 atoms, nBands 1528, 4 states) on 1 node with 4 A100-80GB. Builds: base `54315e95` (master), p1
`bd608a26` (projection reuse), p12 `fe9df38d` (p1 + Löwdin).

**Conclusions:**
- **Projection reuse: keep.** It reproduces base at GPU roundoff and is 27% faster per iteration (25% faster per
  iteration including forces/D3). It also uses 6.5 GiB/GPU less memory, one wavefunction-sized array.
- **Löwdin: no benefit on GPU.** Its per-iteration cost is negligible, but it does not remove the noise floor, and it needed
  more iterations and more failed steps in both B and C. These are single runs, but they agree. Leave it out of production builds.
- **The ~1e-7 Ha floor is still there with the sync on, so it is not the MPI race and not Cholesky.** After one trial
  evaluation, every later evaluation is about 1.2e-7 Ha higher, even at alpha 8e-6, and "Undoing step" does not remove it. Leading
  suspect (unproven): the warm-started LinearPCM solve. About 16-20% of iterations are spent within 1e-6 Ha of the final G.
- No new code commits. cuBLAS zherk was no faster than zgemm. +U orbital caching would save about 3% for about 1.6 GiB, the wrong
  trade on 40GB nodes.

**Still open** (2026-12-29: no result for them in `efficiency_notes.md`):
1. Rerun B_p1 with `fluid-minimize knormThreshold 1e-14` (and 1e-9). If the floor scales with the threshold, it is the fluid.
   About 15 min each in debug.
2. Then use a looser stop for 1e4-Ha systems (`energyDiffThreshold` about 1e-7) to cut the tail.

The other steps of that list are closed: the non-managed build does not fit the 255-atom Ni_B adsorbates on 40GB nodes
("Perlmutter production builds and channels" above), and the production builds were made.

#### DFT-D3 speedup `a37d055f` (GPU results, Perlmutter, 2026-10-29)

`a37d055f` (branch tip `4fe71c77`) rewrites the pair sums in `VanDerWaalsD3.cpp` only (header unchanged): C6
interpolation weights computed once per atom and contracted on plain arrays instead of three tiny matrix products per
ordered atom pair (on GPU each was a cuBLAS call with transfers), neighbor cells listed once per call, threads split the
first atom of each pair, integer powers instead of `std::pow`. The heteronuclear C6 indexing bug in `getPairParams` is
kept on purpose (marked TODO) so results are unchanged; `b758dd5c` (2026-11-05) fixes it, and `4fe71c77` does not
contain that fix.

Tested with the lj-override method ("Testing and benchmarking the van der Waals module" above) in the production
layout, old = the `74dd6931` production builds, new = `4fe71c77` built with the same recipes, back to back on the same
node. D3 per call on the 224-atom slab: 41.3 → 0.26 s (managed build, 40GB node) and 19.3 → 0.20 s (default build, 80GB
node). Old and new agree to ≤5e-15 Ha (energy, EvdW) and ≤1e-14 Ha/bohr (forces); stress and coordination numbers are
identical. End to end on the production configuration (40GB node, managed builds, the 224-atom
`Ni_B/CH2COO/p07V/Mn_Mn-O_O-bi` run), `build-gpu-managed-54315e95` vs managed `4fe71c77`: 30.0 → 19.2 s/iter (−36%),
MEMUSAGE total 42.96 → 36.26 GB per GPU, same trajectory.

The `4fe71c77` builds were promoted to both channels on 2026-10-29 14:40 ("Perlmutter production builds and channels"
above; that section also answers whether the non-managed build fits these slabs on 40GB nodes: it does not). The
per-case table, set-up, workspace (`/pscratch/sd/b/beri9208/claude_scratch/eff_d3/`), job ids and the dated status notes
are in `CLAUDE_log.md`; the write-up is "DFT-D3 speedup `a37d055f`: Perlmutter GPU results" in `efficiency_notes.md`
(`efficiency_testing`).

## Branch notes: analytic orbital forces (`analytic_dof`)

Mac (arm64) sessions, 2026-12-17 to 2026-12-28, each item a team round (lead + advisor + two coders + tester). **Local
only: never pushed, never sent
upstream** (user: "These changes will not be requested for upstream"). Gives the dynamic orbital force d eps_n/dx of each
Kohn-Sham level from one `perturb-ion` linear-response solve (explicit pseudopotential term + self-consistent Hxc
response, -eps dS for ultrasoft), for the crawfish DOF benchmark (`~/vs/research/crawfish/anl/dof_papers/analytic_dof/`).
**Before using or changing it, read `CLAUDE_log.md`, "analytic_dof reference".** That is the full section as it stood
on 2026-12-27: every option's input lines, output files and layouts, how each item was built, the validation numbers
per case and the limits with the measurements behind them. Here: the state of the code, the core run, one headline per
option, and the rules that hold everywhere. Tables and harness are in that crawfish directory.
- **Code state (Mac, 2026-12-29).** `analytic_dof` = **b2a59f5a** since 2026-12-27 (user: "Merge + warning"). Every
  step was a fast-forward to the item branch named, and all of it is local only. Chain: upstream master 34880607 ->
  d8b44c2e (`analytic_dof_a` + `analytic_dof_b` 6492589f: output, multi-atom modes, z-spin, empty bands, Isolated +
  embed fix, empty-band check, |deps| degeneracy grouping) -> 417b5410 (`_kpts_a`: k-points, MPI) -> 636303ea
  (`_plusU_b`: DFT+U) -> 06ba7000 (`_fluid_a` + `_fluid_b`: LinearPCM, exact z-spin XC kernel) -> 8d4c26b5 (`_smear_a` +
  `_smear_b`: smearing, fixed potential) -> 63dfb7f5 (print-only delta_n diagnostic) -> 1f3e5a83 (`_gpu`: a GPU
  use-after-free in that diagnostic) -> b09c422e (`_fc`: `perturb-force-column`) -> ce215de4 (`_scfend`, 2026-12-26,
  user: "Merge locally": `perturb-static` 709c3bb4 + 9e08a840, end-of-SCF fix c84f29d9, hybrid repair ce215de4) ->
  b2a59f5a (`_fcempty`: 93e86fc4 force column with empty bands and open shells, ae619cf2 gauge block of dC removed,
  b2a59f5a true-residual warning; perturb/ and the command doc only).
  - **Not merged, kept local:** `analytic_dof_fix` 5fcfb01b (kernel caps = SCF cap; neither tested cap passes Pt4),
    `analytic_dof_debug_a` a20b2c2c (+ the `DVparts` dump), `analytic_dof_debug_b` c35f9505 (+ env `JDFTX_SPIN_NCUT` /
    `JDFTX_NOSPIN_NCUT` test knobs).
  - **`analytic_dof_symfix` 5ea6a205 (2026-12-28) is not merged and not written up here.** Found by the 2026-12-29
    notes review, from git only. It is b2a59f5a + 39d6e09c ("hessian's integer-fillings normalization term uses the
    occupied-only gradient HC - OC (F Hsub)"), 63832bf4 ("the ultrasoft right-hand side uses the filled bands'
    multipliers too (gradOcc, F Hsub)"), 4cfdbbfe and 5ea6a205 (the force-column warning and doc "no longer call a
    tight solve's stop drift" and "name a third cause, a reference not converged enough"; LinearSolver prints the
    threshold it compares). Worktrees `~/Desktop/jdftx_hold/jdftx_analytic_dof_symfix` and `..._s1only` (39d6e09c
    alone), builds `build_analytic_dof_symfix_claude` and `..._s1only_claude`, record crawfish
    `analytic_dof/symfix_round_2026-12-28/`. Whoever finishes that round writes its results here. Until then, what
    these notes say about the residualTol 1e-9 drift is the 2026-12-27 state.
  - Worktrees: `~/Desktop/jdftx_hold/jdftx_analytic_dof` (at b2a59f5a) and one `jdftx_analytic_dof<suffix>` per branch
    (`_a`, `_b`, `_kpts_a`, `_plusU_a`, `_plusU_b`, `_fluid_a`, `_fluid_b`, `_smear_a`, `_smear_b`, `_debug_a`,
    `_debug_b`, `_fix`, `_gpu`, `_fc`, `_static`, `_scfend`, `_fcempty`). Untouched baseline `jdftx_upstream_34880607` /
    `build_upstream_34880607_claude`. Also there, not described in these notes: detached worktrees
    `jdftx_ojac_1f3e5a83` and `jdftx_ojac_9e08a840`.
  - Mac builds in `~/Desktop/jdftx_hold/`: the current one is `build_analytic_dof_fcwarn_claude` (b2a59f5a, `jdftx` and
    `phonon`). Reference builds of earlier heads, **never rebuild them** (their source worktrees have moved on):
    `build_analytic_dof_claude` (d8b44c2e; its banner prints the configure-time hash 3da8a26e), `..._kpts_claude`
    (417b5410), `..._plusU_claude` (636303ea), `..._fluid_claude` (06ba7000), `..._static_claude` (9e08a840; its banner
    prints b09c422e). Also kept: `..._smear_claude` (8d4c26b5), `..._gpu_claude` (1f3e5a83), `..._fc_claude` (b09c422e,
    `jdftx` and `phonon`), `..._scfend_claude` (ce215de4, `jdftx` only), `..._{a,b}_claude` and
    `..._{debug_a,debug_b,fix}_claude`. Bundle of `analytic_dof_static` on top of 1f3e5a83:
    `~/Desktop/jdftx_hold/analytic_dof_static_handoff/analytic_dof_static_9e08a840.bundle`.
- **Core run.**
  - Input (closed shell): the usual gas input with `spintype no-spin`, no `elec-smearing`, no `elec-n-bands` (all bands
    occupied), `electronic-minimize energyDiffThreshold 1e-12` (never `electronic-scf` here), `symmetries none` when more
    than one atom moves, then `perturb-minimize nIterations 300 algorithm MINRES residualTol 1e-7 residualDiffThreshold 1e-8`
    and one `perturb-ion <sp> <at> <dx0> <dx1> <dx2>` line per moving atom (0-based species / atom; vector in the
    `coords-type` frame, not normalized, everything linear in it). A displacement pattern = one line per atom with its
    displacement per bohr of the pattern coordinate (fractional: (f_p - f_m)/(2 dR in bohr)); the result is then d eps/ds in
    Ha/bohr (x 51.422 = eV/Å). Open shell: `spintype z-spin`, no smearing, `elec-initial-magnetization <M> no` (fixed integer
    fillings filling the lowest bands; O2: 2), `elec-n-bands` as wanted with `converge-empty-states yes`.
  - Output: out-file table after "Eigenvalue derivatives along the perturb-ion mode": `dEps <q> <band> <eps> <dEps> <dEpsDiag>
    <-eps*dO_nn>` (dEps = block eigenvalues inside degenerate sets of consecutive bands within 1e-4 Ha, sorted ascending; the
    diagonal otherwise), plus "Ground state: ||grad*F|| / ||HC*F||, max ||offdiag(Hsub)||" and "Perturbation solve:
    ||A.x + b|| / ||b||" (true residual: trust it over the MINRES line). Files via `dump-name`: `$VAR.dEps` (float64,
    eigenvals layout), `$VAR.dHpert` = C^dH_tot C and `$VAR.dOpert` = C^dO C (complex128, nStates x nBands x nBands,
    column-major). Mixing coefficient (dH_mn - eps_n dO_mn)/(eps_n - eps_m); dHsub's own off-diagonals are gauge-dependent.
- **Options.** Each line says what works and the one thing to get right; the recipe and the checks are in the log.
  - *Several atoms, full 3N Jacobian* (crawfish `analytic_dof/jacobian.py`): `symmetries none` when more than one atom
    moves. The Jacobian takes one restart per atom and Cartesian direction from one stored state (`initial-state` skips
    the SCF, so every run has the same C), with J = dEpsDiag: the sorted dEps column is not linear inside a degenerate
    set.
  - *`perturb-force-column <h> [<richardson>=no]`* (b09c422e; crawfish `jacobian.py k`): after a `perturb-ion` solve,
    the force-constant column d(dE/dx)/ds in Ha/bohr^2, printed as `dForce` rows and dumped to `$VAR.dForce`. Upstream
    phonon's `dr > 0` route (`SpringConstant::getPhononMatrixColumn`) now calls it too. Use h 1e-3 bohr; `richardson
    yes` for norm-conserving, plain for GBRV. Empty bands and open shells (z-spin, integer fillings) work since
    93e86fc4. **Keep residualTol at 1e-7 with empty bands**: at 1e-9 MINRES reports its tolerance while the true
    residual climbs to 1.3-8.4e-6 and the solve grows dC's gauge block. ae619cf2 removes that block before displacing
    (column error 0.077 -> 5.9e-6 Ha/bohr^2 on GBRV CO), and b2a59f5a prints `WARNING: perturb-force-column: ...` when
    the true residual is above 2e-7; phonon's route has no warning. The cause of the drift was not isolated as of
    b2a59f5a (see `analytic_dof_symfix` above). Refused: smearing, fluids, other or non-perturb-ion perturbations,
    non-integer fillings. Not tried: k-points, +U, MPI.
  - *`perturb-static [<only>=no]`* (9e08a840): static orbital forces. What the user meant by "analytical" orbital
    forces: the band split of the Hellmann-Feynman force (Bader, Henneker & Cade 1967; "static" in Averill & Painter
    1986), not the dynamic d eps/dx above. Give it beside one commensurate `perturb-ion` mode and no other perturbation
    (else it dies); `perturb-static yes` returns before the MINRES solve. Add `debug Forces`: without it forceNL is
    not printed and sum rule A cannot be checked. Output: `dEpsStatic` rows in their own table, a `Static sum rule:`
    line, files `$VAR.dEpsStatic`, `$VAR.dHstatic`, `$VAR.dOpert`. Sum rule A, sum_q w_q sum_n f staticDiag =
    -(forceLocElec + forceNL).mode, is the check. Bonding verdict (user): sign of the cohesive value c_n = static_n +
    remainder / N_electrons, never of raw static. Passes with empty bands pick their basis at start-up, so pin it: one
    `perturb-static yes` pass with `State` in `dump End` writes the rotated orbitals, and passes with that state as
    `initial-state` agree to 8e-16 in the whole dHstatic. On z-spin states use the pass's own force blocks. Spec:
    crawfish `analytic_dof/static_round_2026-12-24/SPEC.md`; harness `analytic_dof/static.py`. Not tested: phonon, GPU.
  - *k-points and MPI* (417b5410): add `kpoint-folding`, optionally `kpoint` for a shifted mesh, and `dump End ...
    Kpoints` (the table has no k or spin column). Automatic symmetries work for ONE perturb-ion line; a multi-atom mode
    needs `symmetries none`. The reduced k list belongs to the mode: match k across runs by coordinate (k or -k mod G,
    same spin), never by q. Pin `fftbox` when comparing symmetric and non-symmetric runs. MPI: `mpirun -np N jdftx
    -c 1`; np > nStates works.
  - *DFT+U* (636303ea): `add-U` with commensurate `perturb-ion` only (NC and ultrasoft, no-spin and z-spin, Gamma and
    k-points, several MPI processes, U on the moved species or on another). `dump End ... RhoAtom`. Runs without add-U
    are bit-identical. Refused for phonon, incommensurate, and perturb-Vext / rhoExt / E-field.
  - *z-spin* uses the exact two-spin XC kernel since f46acb10 (06ba7000). libXC + spin and meta-GGA still use the
    finite-difference kernel, which makes the Hessian asymmetric and floors MINRES.
  - *Implicit solvent* (06ba7000): `fluid LinearPCM` with pcm-variant GLSSA13 (the default) or CANDLE, with or without
    `fluid-cation` / `fluid-anion`. Put `fluid-minimize knormThreshold 1e-15` in the SCF AND in every run that reads its
    state (production's 1e-13 moves levels by up to 5.5e-7 Ha). With Isolated or Slab truncation keep
    `coulomb-truncation-embed`. With ions on an even FFT grid the inner fluid solves stall and stop at their best
    iterate (the run prints a `getdVfluid: n of m fluid solves stopped at their best iterate ...` line, and a WARNING
    when best/r0 > 1e-4); odd grids converge. NonlinearPCM, SaLSA, classical-DFT fluids and the other LinearPCM variants
    die.
  - *Smearing and fixed potential* (8d4c26b5): `elec-smearing` (Fermi, Gauss, Cold, MP1) at fixed N, and `target-mu`
    with smearing only (refused with constrained magnetization); with k-points, z-spin, add-U, LinearPCM. Production
    recipe: a density-mixing SCF reference (Haux residual ~1e-10, top band empty, `dump End State BandEigs Kpoints
    Fillings`), then one analytic run per mode reading it with `wavefunction read` and `elec-initial-eigenvals` (the
    run dies without the eigenvalues); trust levels in the density (f > ~1e-6) and cluster sums; check the printed true
    residual and the Smearing line's WARNINGs. Use MINRES: `algorithm CG` with smearing is not covered.
  - *`JDFTX_DELTA_N`* (63dfb7f5): print-only diagnostic of the part of a finite difference that the linear XC kernel
    does not give. Off unless the variable is set; with it unset the output is byte-identical.
  - *On a GPU* (Perlmutter, 2026-12-23): builds of record `~/jdftx_compile_test/ben/build-gpu-analytic-dof-1f3e5a83`
    (default) and `build-gpu-managed-analytic-dof-1f3e5a83`, in no channel, so perlStuff never picks them. Launch with
    the build's own `run_env.sh` and `srun <build>/jdftx_gpu`, with `JDFTX_GPU_SYNC_MPI=1`, WorkDir and every file on
    /pscratch (the job script is in the log). They are 1f3e5a83: `perturb-force-column`, `perturb-static` and the
    end-of-SCF fix have not run on a GPU. `perturb-test` / FD tests segfault on the GPU (upstream `sampleField`), so
    run them on CPU. Use the managed flavor only where the default does not fit (1.13-1.70x the default's time). The
    solve needs 1.3-2.5x the SCF's memory.
- **End-of-SCF fix and hybrid ACE repair** (c84f29d9 and ce215de4, 2026-12-25; in `analytic_dof` since 2026-12-26; user:
  "Commit root fix").
  - The problem, in upstream 34880607 and in every head up to 9e08a840: with empty bands, an SCF's eigenvals file
    differs from the eigenvalues recomputed from its dumped orbitals (GBRV O2 2e-8 to 6e-8 Ha, CH4 2e-7, TiCl4 6e-7 to
    1.2e-6), because the end-of-run rotation and the `converge-empty-states` band minimization change the orbitals
    without updating the potential. A restart at the minimizer's roundoff floor repeats it, so never re-converge a ref
    that way. References made by those builds keep the offset: check eps between passes, not against the file.
  - The fix (`keepFilledSubspace` in `electronic/ElecMinimizer.cpp`; fixed fillings with the variational minimizer, not
    `electronic-scf`, not smearing) leaves the filled subspace alone. File against recomputed levels: 1.6e-13 Ha.
    **Behaviour change:** the eigenvals file is now sorted within the filled and within the empty bands, not across
    them, and fixed fillings keep their orbitals.
  - **An upstream bug, repaired on the way (ce215de4):** after `bandMinimize` the ACE exchange operator stays marked
    ready, so a hybrid total-energy run with `converge-empty-states yes` computes no full exchange in any electronic
    solve after the first (H2 PBE0, second ionic step: Etot 2.04e-3 Ha off at the same geometry, gradient without
    exchange). Hybrids tested on H2 only (no k-points, spin, range separation, np > 1, fluid). Every other branch and
    upstream still have the bug; not sent upstream.
  - Not tested: z-spin with k-points, +U, GPU, geometry optimization, fractional fixed fillings.
- **Rules that hold everywhere** (the full Limits bullet, with the measurement behind each rule, is in the log).
  - Fillings: fixed integer fillings, or fractional ones through `elec-smearing`. Fixed fractional fillings without
    smearing are refused, including uniform fractional scalar fillings that upstream accepted: a regression. Spin, +U,
    fluids and smearing work with commensurate (q = 0) `perturb-ion` only. No noncollinear, EXX, meta-GGA.
  - Ask `residualTol 1e-7`, never lower, and trust the printed true residual ("Perturbation solve: ||A.x + b|| /
    ||b||") over the MINRES line.
  - Empty-band dEps are valid only if the empty bands are converged (the run prints "Empty bands: ||grad*(1-F)|| /
    ||HC*(1-F)||" and warns above 1e-5); top-of-window empty bands are not valid. Diffuse empty levels (vacuum-side
    empty levels of slabs, Pt4's empty clusters, MnH's empty minority levels) miss FD by 0.002 to 0.05 eV/Å with neither
    in error: where the XC density n + nCore rings through zero, d eps/dR is defined only to about that (debug round,
    2026-12-23; cause measured on Sgp, Sg and MnH, 0.88 of the miss attributed on Pt4, inferred on the other slabs).
    Use levels in the density: levels with f > 1e-3 stay within 0.005 eV/Å (6346 / 6346).
  - Degenerate sets are grouped by a fixed 1e-4 Ha (PerturbationSolver.cpp ~316, `shortcut:` comment): clusters split
    1e-5..1e-4 Ha come out as block eigenvalues of the whole set (compare cluster traces), and pairs split
    ~1e-7..5e-6 Ha are not grouped and need FD at large steps (0.02 / 0.04 bohr) or straight pairing.
  - With PBE keep atoms off FFT grid points. On them MnH's eps(u) has a |u| kink (the analytic value is a one-sided
    slope and central FD misses), and the in-plane h-BN mode's eps is sharp on a ~0.005 bohr scale (FD meets the
    analytic value only at steps of 0.00125 / 0.0025 bohr).
  - No-spin with empty bands at k-points: the SCF creeps to the iteration cap (ZrO2, with and without U), so give
    no-spin runs occupied bands only.
  - The XC kernel density cap is 1e-12 without spin and 1e-9 with z-spin, so a closed shell run as z-spin does not
    reproduce its no-spin run on diffuse empty levels.
  - Reproducibility: claim no MPI or thread independence better than ~1e-7 Ha/bohr on fluid cases. CANDLE + ions slabs
    reproduce to ~6e-7 Ha/bohr per level (~3e-5 eV/Å) on the CPU and the default GPU build, and to ~1.1e-6 with the
    managed build (one Sc pair); mechanism not established (untested: FFTW_MEASURE plan choice, and the FD step in
    getdVfluid). A z-spin run from LCAO is not bit-reproducible, even at -c 1 (9.3e-7 Ha/bohr), while two builds
    reading one state agree to 3e-11.
  - Symmetry reduction: a perturb-ion run keeps only the operations that leave the displacement invariant, so it
    cannot read a full-group reference; make the reference with `symmetries manual` and the reader's `symmetry-matrix`
    lines (a `jdftx -n` dry run with `debug Symmetries` prints them) or with `symmetries none`. At a generic geometry
    compare reduced and unreduced runs only to ~1e-6: each side is the derivative of its own SCF. End the band window
    on a complete degenerate cluster.
- Grid registry (egg-box) bounds the DOF of SG15 at 40 / 160 Ha: a rigid translation of CO gives |dEps| up to 1.73e-3
  Ha/bohr (0.089 eV/Å), 4.8e-4 (0.025 eV/Å) at `elec-cutoff 40 320` (10 Å box), so it is mostly the density grid. It
  depends on the molecule: NF3 0.0094, NH3 0.0065 eV/Å at 40 / 160; GBRV 20 Ha NF3 0.0016. Reported as the grid
  uncertainty of the analytic value (user's decision 2026-12-17; no denser grid).
- **Checked** (Mac unless noted, against finite differences; the numbers per case are in the log, the tables in
  crawfish `analytic_dof/`; calc trees under `calcs_local/research/crawfish/anl/dof_papers/analytic_dof/runs/`, on the
  Ext4TB drive since the 2026-12-22 move).
  - Molecules (2026-12-17, `analytic_compare.csv`): the 15 priority molecules (N2, CO, P2, SiO, BF, ClF, NO+, CN-, NH3,
    PH3, NF3, CH2O; z-spin O2, S2, SO) on GBRV 20 Ha and SG15 40 Ha against the benchmark's ±0.01 Å central
    differences: 160 / 164 levels within 0.005 eV/Å (median 0.0007), 164 / 164 sign classes at 0.05 eV/Å equal to FD
    and to PySCF CPKS. The 4 misses are CO SG15 40 Ha: the stored FD's step error on the grid-registry ripple.
  - k-points (`kpts_compare.csv`): Si, c-BN, a buckled h-BN slab and a z-spin O2 crystal: every level within
    0.005 eV/Å and every sign class equal; np 2 / 4 = np 1 reading one state to <= 1e-11.
  - +U (`plusU_compare.csv`): Si, c-BN, an O2 crystal, CO, TiCl4, ZnS, ZrO2, MnH: sign classes (0.05 eV/Å) equal on all
    3574 levels; the levels outside 0.005 eV/Å are near-degenerate pairs and clusters.
  - Fluids (`fluid_compare.csv`): 345 / 347 levels within 0.005 eV/Å and every sign class equal, production NO2+ in
    CANDLE + ions included (8 / 8); the 2 misses are O2 minority pairs that the no-fluid twin misses too.
  - Smearing (`smear_compare.csv`): every cluster with f > 1e-3 within 0.005 eV/Å on all 18 cases (6346 / 6346), the
    production-like Cu(111) 2x2 + O slab in CANDLE + ions at fixed mu included.
  - Static (`static_tests*.csv`, 1162 rows): <= 2.5e-7 Ha/bohr against a frozen-potential FD on the 32 stored tags of
    the 15 priority molecules; sum rule A <= 8.5e-11.
  - Force column: CO, CH2O, NH3: SG15 |K - K^T| <= 2.4e-7, GBRV columns meet same-step SCF central differences to 1e-4.
  - GPU (Perlmutter, 2026-12-23): without fluid the default GPU build matches the Mac to 1e-11 to 3e-9 at np 1 and
    np 4; the CANDLE + ions slabs fail the 1e-7 gate because those runs do not reproduce to it anywhere.
- **Upstream bugs found** (in upstream 34880607; none sent upstream; file, line and evidence for each are in the log).
  - Fixed on the branch: `dHtau` passed `eVars.F[qnum.index()]` (the SPIN index) to EnlAndGrad, so every perturb run on
    > 1 process at k-points died at the `operator*` assert (dfbfcbe2); the perturbed-atom symmetry filter compared
    rot*pos + a with pos exactly and dropped true symmetries that map the atom onto a periodic image (f7826987); the
    explicit local term `-D(Vlocps)` had a face term under Isolated + embed (d8b44c2e); the stale ACE mark in hybrid
    runs with `converge-empty-states yes` (ce215de4, above); perturb-test's testGradientIsZero read grad[0] on every
    process (ce495c45).
  - Not fixed as of b2a59f5a: `core/ScalarFieldArray.h:126` `operator-(const&, &&)` returns in2 - in1. LinearPCM zeroes
    the Nyquist planes of an even FFT grid only in the right-hand side (LinearPCM.cpp:67), so with ionic screening the
    fluid CG stalls; even the SCF's fluid solves hit the 400-iteration cap. Reading a fillings file on a mesh whose
    weights are not binary fractions demands one band more (ElecInfo.cpp ~166-182), and ElecInfo.cpp:127 dies on one
    process only. A ZrO2 4x4x4 SCF with automatic symmetries and with `symmetries none` differs by 2.0e-6 Ha in Etot.
    `SpringConstant::dsqEloc` has the Isolated + embed non-commutation too. `perturb-minimize nIterations 0` returns
    before checkSupportedFeatures; testVPT reads atpos[1] of species 0 even when it has one atom;
    `perturb/LinearSolver.h:240`'s stop message prints residualTol where it means residualDiffThreshold, and its MINRES
    has no best-iterate guard; the die at `PerturbationSolver.cpp` ~129 names a nonexistent command; a
    `perturb-wavevector` run without `perturb-incommensurate-wavefunctions` dies "Error opening file '' for reading.";
    `perturb-test` / FD tests segfault on the GPU (`sampleField`).

## Log

Newest first. Older entries, superseded statements and the detail behind the results above are in `CLAUDE_log.md`
(2026-10-20 to 2026-12-27; read it only when that history is needed). Each line here is a headline; the machine and
branch sections above hold the current state.
- 2026-12-29 (Mac, notes review): this file reorganized. History and validation detail moved to `CLAUDE_log.md`, and
  the save / load aliases now carry that file. Checked that day, over ssh where remote: Perlmutter's channels are still
  `4fe71c77`, and every Perlmutter production build has an empty `CMAKE_BUILD_TYPE` (no `-O`; note under the cluster
  recipe); Anvil production is still `build-gpu-projv2-b1829b81`, with no prod root and no held jobs; Alpine's channels
  are unchanged; `vib_chk`, `proj_efficiency_v2` and `lowdin_dumps` are upstream (PRs #450, #461, #462);
  `xc_noncollinear_mpi_fix` still has no commits.
- 2026-12-28 (Mac): `analytic_dof_symfix` 5ea6a205 exists (4 commits on b2a59f5a), not merged and not written up
  (analytic_dof branch notes, "Code state").
- 2026-12-27 (Mac): `analytic_dof` -> b2a59f5a: `perturb-force-column` with empty bands and open shells, gauge block
  removed, true-residual warning (user: "Merge + warning").
- 2026-12-26 (Mac): `analytic_dof` -> ce215de4 (user: "Merge locally"): `perturb-static`, end-of-SCF fix, hybrid ACE
  repair; the crawfish harness regressions pass on the merged build.
- 2026-12-25 (Mac): end-of-SCF fix c84f29d9 and hybrid ACE repair ce215de4 on `analytic_dof_scfend` (user: "Commit root
  fix"); cause of the eigenvals-file offset found.
- 2026-12-24 (Mac): `perturb-force-column` (b09c422e) and `perturb-static` (9e08a840) written and validated.
- 2026-12-23 (Mac, Perlmutter): analytic_dof debug round (delta_n diagnostic 63dfb7f5), Perlmutter GPU round (builds
  `build-gpu-{,managed-}analytic-dof-1f3e5a83`), full 3N Jacobian driver.
