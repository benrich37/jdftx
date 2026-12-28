# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

> **This file lives only on the orphan branch `claude-md`.** Never commit it to `master` or any code branch, so it
> can't end up in PRs from this fork. Each clone ignores it locally (`/CLAUDE.md` in `.git/info/exclude`, not
> `.gitignore`), and you must never add it with `git add -f`. Claude Code agents on several machines share it
> through `origin/claude-md`, so keep it in sync:
> - **Before reading it, update from the remote:** `git fetch origin claude-md:claude-md && git load-claude-md`
>   (without the alias: `git show claude-md:CLAUDE.md > CLAUDE.md`). If the fetch is refused as non-fast-forward,
>   the local branch has unpushed saves: push or reconcile them first. Loading overwrites the working copy, so
>   save any local edits before you load.
> - **After every edit, save and push:** `git save-claude-md "what changed" && git push origin claude-md`.
>   `save-claude-md` commits the working-tree file to `claude-md` without switching branches. Both aliases are
>   local to each clone's `.git/config`; if `git save-claude-md` says "not a git command", run the setup below.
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
>
> **First-time setup in a new clone** (run once from the repository root; safe to re-run). Before setup you can
> read this file with `git fetch origin claude-md && git show origin/claude-md:CLAUDE.md`.
> ```bash
> git fetch origin claude-md:claude-md
> grep -qxF /CLAUDE.md .git/info/exclude || echo /CLAUDE.md >> .git/info/exclude
> git config alias.load-claude-md '!git show claude-md:CLAUDE.md > CLAUDE.md && echo "CLAUDE.md restored from claude-md"'
> git config alias.save-claude-md '!f() { parent=$(git rev-parse --verify -q refs/heads/claude-md) || { echo "no local claude-md branch (git fetch origin claude-md:claude-md)"; return 1; }; blob=$(git hash-object -w CLAUDE.md) || return 1; if [ "$blob" = "$(git rev-parse claude-md:CLAUDE.md)" ]; then echo "CLAUDE.md unchanged; nothing to save"; return 0; fi; tree=$(printf "100644 blob %s\tCLAUDE.md\n" "$blob" | git mktree) && commit=$(git commit-tree "$tree" -p "$parent" -m "${1:-Update CLAUDE.md}") && git update-ref -m "save-claude-md" refs/heads/claude-md "$commit" "$parent" && echo "claude-md -> $(git rev-parse --short "$commit"); push with: git push origin claude-md"; }; f'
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
  are NOT covered). On 2026-11-05, with the user's permission, the hook was committed as perlStuff `3121f8b`, merged
  with the user's 2026-10-21 local-run commits (`6e4a92b`, `0a64e90`) as `f15b6fd`, and pushed to `origin/master`.
  The Perlmutter working copy was fast-forwarded after a check that the opt4 production path is unaffected. As of
  `1fb5533`, perlStuff also ignores `__pycache__` and its `CLAUDE.md` describes the resolver. That file also holds the
  user's keep-synced rule for the Perlmutter working copy and the Anvil to-do list. Pushes from Perlmutter go over SSH
  (`pushurl`); the https remote has no credentials there. Every clone that pulls master (laptop, Anvil) gets the
  resolver too. Without `~/jdftx_prod`, it falls back to `$JDFTx_GPU`/`$JDFTx` unchanged.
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

### Porting the build channels to another cluster, and choosing node types (for the Anvil agent)

Written by the Perlmutter session, 2026-11-05. Everything below was built and measured on Perlmutter only. The
resolver code is on perlStuff `origin/master` (`f15b6fd`; see the next paragraph and "Where Anvil differs"), but
`~/jdftx_prod`, the promote script, the build driver and the research-repo `CLAUDE.md` are not on Anvil. So those
parts are a spec to reimplement, not files to copy. Ask the user before you patch the
live job-launch code (every queued job picks the change up when it starts), before you write into a shared group
directory, and before you submit any job.

**Why it exists.** The user rebuilds JDFTx faster than queued jobs start, and resubmitting a job loses its queue
position. `sbatch` copies the job script and (with the default `--export=ALL`) the submitting shell's environment at
submission, and Slurm can't change either for a pending job. What the job *reads when it starts* (an imported Python
module, a sourced file, a symlink) can still change. So the choice of build moved from submission to job start.

**Parts** (~150 lines in total on Perlmutter; resolution order and fallback are in the section above):
- *Immutable, versioned build directories* (`build-gpu-[managed-]<tag>-<commit>`, ~430 MB each plus a ~60 MB source
  worktree) on persistent storage, never purgeable scratch. Never rebuild into an existing directory. The build driver
  (see `build-eff-4fe71c77.sh` above) checks that the source worktree is at the intended commit and refuses an existing
  build dir. In the same shell that ran cmake and make, with the modules still loaded, it writes two files:
  `run_env.sh` (exports that shell's `LD_LIBRARY_PATH`, plus `MPICH_GPU_SUPPORT_ENABLED=1` and `JDFTX_GPU_SYNC_MPI=1`)
  and `BUILD_INFO` (`commit=`, `flavor=`, `built=`, `modulefile=`, `modules=`).
- *Channels:* symlinks `<prod root>/channels/{managed,default}` pointing at build dirs. `channels/HISTORY` is
  append-only (`<ISO time> <channel>: <old> -> <new>`) and doubles as the rollback list.
- *`jdftx-promote <channel> <build dir>`* refuses a build that has no `run_env.sh`, shows any `not found` in
  `ldd` run under its `run_env.sh`, or sits on scratch. An optional GPU dry run (`jdftx_gpu -n -i in`) checks a small
  input. The script then swaps the link atomically (`ln -sfn <build> .<ch>.new && mv -T .<ch>.new <ch>`; a bare
  `ln -sfn` unlinks before it creates, so a job starting in between would see no channel) and appends to HISTORY.
- *Resolver* `resolve_build(gpu, log_fn) -> (exe, run_env or None, reason)`. It is called by the single function that
  builds the launch command, so ~40 perlStuff scripts change with one 8-line edit there. The override file is read from
  `$SLURM_SUBMIT_DIR`. A target with no `/` is a channel name; anything else is a build dir or executable path. The
  resolver follows symlinks to a real path, caches the result per process, and logs the executable, the rule that won
  and the `BUILD_INFO` line. Any exception means: log it and fall back to the frozen legacy variable, never crash.
- *Launch string:* `. <build>/run_env.sh && srun <build>/jdftx_gpu`. The environment applies to that launch only.
- *Adopt table* `<prod root>/adopt` (`<frozen legacy exe path> <channel>` per line). This is what moved jobs that were
  already queued: each one had frozen a build path at submission. Without the table, they all stay on the old build.
- *Job scripts:* `export JDFTx_GPU_CHANNEL=<channel>`, with no `export JDFTx_GPU=...` and no JDFTx module loads. To
  retarget one queued job (also for its later resubmissions), run `echo <channel or build dir> > jdftx_build` in its
  directory.

**Rollout that worked:**
1. Mock-test the resolver: override, channel variable, adopt, and a channel-name typo that must fall back.
2. Make patched *copies* next to the originals (`*_rollout_test.py`).
3. Run a debug job: NO3H single point at np=1. Every resolution path must reproduce the reference F to ~1e-12 Ha.
4. Run a 4-rank check with the production SBATCH block (Pt fcc, 4x4x4 k). Expect `Run totals: 4 processes, 128
   threads, 4 GPUs` and equal peak memory on every GPU.
5. Get the user's OK, then rename the copies over the originals.
6. Confirm in the first production job's log that it resolved through the adopt table.

**Where Anvil differs** (cross-check with the Anvil section below):
- The launcher is `mpirun -np N`, not `srun`. `run_env.sh` must therefore also put the matching OpenMPI on `PATH`;
  `LD_LIBRARY_PATH` alone is not enough. The binary's RPATH covers gcc and OpenMPI but not OpenBLAS, FFTW, GSL or CUDA,
  so `run_env.sh` (a frozen copy of the `anvil-env.sh` module loads, or a `PATH`+`LD_LIBRARY_PATH` snapshot) is what
  makes runs independent of the submit shell. Test it from a clean shell:
  `env -i HOME=$HOME bash -l -c '. <build>/run_env.sh && ldd <build>/jdftx_gpu | grep "not found"; which mpirun'`.
- The launch path on Anvil is the same perlStuff `get_exe_cmd` (Anvil session's findings in the Anvil section). Since
  2026-11-05 the resolver is on perlStuff `origin/master` (`f15b6fd`), so **the next `git pull` in Anvil's `~/perlstuff`
  puts it live for every pending Anvil job**. Mock-tested on Perlmutter (2026-11-05, merged code, job Python, Anvil's
  frozen string `mpirun -np 2 .../build-gpu/jdftx_gpu`, `use_srun=False`). With no `~/jdftx_prod` on Anvil, the launch
  string comes out byte-identical to before, so the pull is inert for jobs. The log gains two lines: `JDFTx build: ...
  [$JDFTx_GPU as frozen at submission]` and `No run_env.sh for this build`. To use channels on Anvil, the resolver needs
  two changes:
  (a) **The adopt table can't match Anvil's frozen string.** The parser keeps only lines with exactly two
  whitespace-separated fields and compares build dirs. The full string with `mpirun` has too many fields, and a
  path-only key is compared against the whole frozen string, launcher included. Both fail silently, with no `WARNING`.
  Fix: match on the string's last token (the executable).
  (b) **A resolved channel loses the launcher.** With `use_srun=False`, `get_exe_cmd` returns `. <build>/run_env.sh &&
  <build>/jdftx_gpu`, which has no `mpirun`. Fix: keep the frozen string's prefix before the executable (`mpirun -np 2`),
  or build the launcher from `$SLURM_NTASKS`.
  Both fixes are untested. `calc_helpers.py` and `jdftx_channel.py` are shared with Perlmutter production, so any change
  there must leave the `srun` path and the two-field adopt lines working exactly as they do now. Test both machines'
  cases (the four in "Rollout that worked", plus the Anvil string) before pushing, and ask the user before pulling it
  on either cluster. The user wants these Anvil changes to come from Anvil sessions (2026-11-05). perlStuff's
  `CLAUDE.md` ("Anvil: what the build channels will need") has the same to-do list next to the code, plus the
  check list for changes to `get_exe_cmd`.
- The current build is in the shared group dir `/anvil/projects/x-chm260113/Software/JDFTx/`. Ask the user where the
  production root and the new versioned build dirs should live. Never repoint or rebuild what others run.
  *Answered (Anvil, 2026-11-05):* builds go in that projects Software dir; see "Where Anvil builds live" in the Anvil section.
- Node types: partition `ai` has 21 nodes with 4x H100, besides the 16 nodes with 4x A100 in `gpu`. That comes from
  the Anvil session's `sinfo` (2026-11-05); the user's H100 access is unconfirmed (see the Anvil section). The JDFTx CMake
  ignores `CUDA_ARCH`/`CUDA_CODE` (they have been gone since b202b5f5, also at 52548a96); only `CUDAARCHS` matters. The
  Perlmutter `CUDAARCHS=80` library holds sm_80 SASS plus compute_80 PTX (`cuobjdump`), so an sm_80 build would
  probably JIT-compile on H100 rather than fail. For H100 nodes, build natively with `CUDAARCHS="80;90"` or `90`, and
  give each node type its channel the way Perlmutter pairs `managed` with 40GB.
- A managed-memory flavor (`-D CudaManagedMemory=yes`) needs CUDA 12.x, because the prefetch code does not compile
  with 13.x; Anvil's `cuda/12.6.1` qualifies. Use it only for systems that don't fit in GPU memory. On Perlmutter A100s
  it was ~1.55x slower than the plain build on 220-228-atom slabs and ~5x slower on a small molecule.
- Untested idea for mixed GPU types: an `auto` channel that picks the flavor from the GPU the job lands on
  (`nvidia-smi --query-gpu=name,memory.total --format=csv,noheader` at resolve time). Jobs could then accept either
  node type and draw from the larger pool. Perlmutter doesn't do this; its node constraint and channel are set by hand.

**Using the allocation well: the method transfers, the numbers don't** (Perlmutter, 2026-11-01 to 11-03):
- Optimize work per calendar day, (ElecMinimize iterations per job) / (queue wait + wall time), not speed per
  iteration. 80GB + `default` was 1.55x faster per iteration, but 80GB 3-5 h jobs waited a median ~214 h, against
  ~24 h on 40GB (all users' jobs that started 2026-11-02/03). Estimated throughput: 40GB + `managed` 5 h ~450-600
  iterations/day, 80GB 5 h ~120. Data sources: `sacct` Submit/Start/Elapsed (use Elapsed, not End-Start, across DST)
  and iteration counts in the `out` files.
- Read the scheduler limits before choosing a strategy: `scontrol show config | grep -i "prior\|sched"` and
  `sacctmgr show qos <qos> format=name,maxwall,maxjobspu,maxsubmitpu,maxjobsaccruepu`. Perlmutter `gpu_regular` has
  `MaxJobsAccruePU=2`: only the user's 2 oldest pending jobs age, so jobs start in pairs, in submit order. A deeper queue
  then adds nothing, and a resubmitted segment goes to the back. `PriorityWeightFairShare=0` there.
- Each restart costs ~10-20 min (re-convergence plus the lost partial ionic step). Fewer, longer jobs should raise
  throughput as long as the wait grows more slowly than the wall time (longer than 5 h untested on Perlmutter).
- You can move your own pending jobs to another node type without losing queue position (NERSC):
  `scontrol update JobId=<id> Features="gpu&a100&hbm40g"`. Write the matching `jdftx_build` file first, because moving
  from 80GB to 40GB with `default` OOMs. On Anvil, test whether users may change `Partition=` or `Features=` this way.
- Compare charge rates per node type. On Perlmutter, hbm40g and hbm80g both bill 128 per node-hour. Anvil's GPU
  charging was not in the public docs on 2026-11-05; check the Anvil user guide or `mybalance`-style tools there.

### Anvil (Purdue, A100)

A working GPU build lives in `/anvil/projects/x-chm260113/Software/JDFTx/`: `anvil-env.sh` (modules),
`run-cmake-gpu.sh` (cmake), `build-gpu/`, and `examples/gold_sp/asubmit.sh` (a job script known to work). Its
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
- This build predates `544d0e78`, so it ignores `JDFTX_GPU_SYNC_MPI`. It is also built without `CudaAwareMPI`,
  which the race described above requires. Pull `544d0e78` or later before rebuilding with `CudaAwareMPI=yes`.

**Anvil state and job-launch path (Anvil session, 2026-11-05; read from files and Slurm, nothing run):**
> *Anvil, 2026-11-28 (Mac session over ssh: `~/.bashrc_export`, the builds' `STATUS` files, run headers of the outs):*
> **the production build has the D3 heteronuclear C6 fix.** `$JDFTx_GPU` is
> `mpirun -np 2 .../Software/JDFTx/build-gpu-projv2-b1829b81/jdftx_gpu` (fork `proj_efficiency_v2` `b1829b81`, contains
> `b758dd5c`, prints `git hash b1829b8`) since 2026-11-16 21:18 EST, verified that day (gpu-debug job 22260266; its
> `STATUS` and `.../claude_scratch/build_tests/projv2-b1829b81/RESULTS.md`). Before: `build-gpu` (`52548a96`) up to
> 2026-11-10, then `build-gpu-eff-4fe71c77` (no fix) 2026-11-10 to 11-16. NO3_ads_gen outs agree: all 91 Anvil runs that
> started 2026-11-17 to 11-25 printed `b1829b8`, the last `4fe71c7` run started 2026-11-16 18:58, and the 8 jobs that
> ended 2026-11-26 to 11-28 also ran `b1829b8`. An Anvil out whose last run is `52548a96` or `4fe71c7` is old D3 only
> because that job ran before the switch. The two bullets below that name `build-gpu` as production are 2026-11-05 state.
- Builds in the group dir: `build-gpu/` (2026-09-21, the `52548a96` build above) and `build-gpu-cur/` (2026-10-22). The
  shared `jdftx-git` is now at upstream `e305ab5d`, which contains `544d0e78`. Both builds have `CudaAwareMPI=OFF`,
  `CMAKE_CUDA_ARCHITECTURES=80` and profiling on. **Both have an empty `CMAKE_BUILD_TYPE`**, and `flags.make` shows
  `CXX_FLAGS = -Wall -Wno-unused-result -ftemplate-depth-512 -DGPU_ENABLED` with no `-O`. Host code is therefore built at
  gcc's default -O0, which confirms the mbook2019 pitfall on Anvil. Add `-D CMAKE_BUILD_TYPE=Release` to the next Anvil build.
- Production `$JDFTx_GPU` comes from `~/.bashrc_export` (sourced by `~/.bashrc`):
  `"mpirun -np 2 /anvil/projects/x-chm260113/Software/JDFTx/build-gpu/jdftx_gpu"`, which is the old build and includes the
  launcher. `sbatch` freezes it at submission.
- Job scripts (`anvil_submit.sh` in each calc dir: partition `gpu`, `--ntasks=2 --gpus-per-node=2`, 1 h) source
  `anvil-env.sh` and then run `python /home/x-brich/perlstuff/opt4.py`, **both read at job start**. `opt4.py` sets
  `use_srun=False` when the work dir contains `anvil`, and `get_exe_cmd` returns `$JDFTx_GPU` as it is. A resolver in
  `~/perlstuff/helpers/calc_helpers.py` would therefore reach jobs that are already queued. On Anvil the adopt key is the
  whole frozen string, launcher included. It also means **every `git pull` in `~/perlstuff` changes the code that all
  pending jobs will run**. The 2026-11-05 fast-forward to `0a64e90` was checked: `apply_local_protections` does nothing on
  Anvil (`SLURM_JOB_ID` is set), and `oid["gpu"]`/`oid["ddec6"]` have defaults. Later on 2026-11-05, with the user's
  OK, it was fast-forwarded again to `1fb5533` (resolver included). Before the pull, `jdftx_channel.py` from
  `origin/master` was mock-run on Anvil with the real `$JDFTx_GPU` and a pending job's submit dir. There is no
  `~/jdftx_prod`, no `JDFTX_PROD_ROOT`/`JDFTx_GPU_CHANNEL`, and no `jdftx_build` file in any pending job's dir, so the
  launch string came out byte-identical. The resolver is now live on Anvil but changes nothing until a prod root exists.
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
  First build: **`build-gpu-eff-4fe71c77`** (fork `efficiency_testing` 4fe71c77, the same code as tip 6a74e4e2 and as
  Perlmutter's channels; Release; `-O3 -DNDEBUG` in `flags.make`; sm_80; CudaAwareMPI OFF; default flavor; 563 MB plus a
  210 MB source tree; `make -j16` on login00 ~10 min). Login-node checks passed: from `env -i` shells, with and without a
  login profile, `ldd` shows 0 not found and its own `libjdftx_gpu.so`, and `mpirun` is OpenMPI 4.1.6 matching
  `libmpi.so.40`. The CPU `jdftx -n` dry run succeeded (git hash 4fe71c7). **Status: unverified, not used by any job.**
  Next: a `gpu-debug` reference comparison against `build-gpu` (README check 2), then a 40GB production-like run
  (check 3). The Anvil GPUs are A100-SXM4-40GB (from `out` files), and production jobs run 2 ranks × 64 threads.
  **gpu-debug test 2026-11-06 (job 21984568, g003, production layout): all checks passed**; `STATUS` marked `status=verified`
  on 2026-11-06 with the user's OK (scope: the 54-55-atom NO3_ads_gen class; not used by production yet). Write-up: `/anvil/scratch/x-brich/claude_scratch/build_tests/eff-4fe71c77/RESULTS.md`.
  - Case: the 55-atom VN4 production slab, from LCAO, 15 vacuum + 15 fluid iterations.
  - New vs old at equal np: slab np2 final ΔG 3e-12 Ha (≤2.6e-8 at any iteration), forces 4e-7. HNO3 ΔF ≤2e-10 at
    np1 and np2.
  - Slab speed: 1.22× per ElecMinimize iteration, D3 27× per call (1.39 → 0.051 s), setup 25% faster, run 23% shorter.
    Memory 8 GB/GPU at np2, 14.6 GB at np1. All 66 held jobs are 54-55-atom systems of this kind.
  - np1 vs np2 already differs from LCAO, the same way in both builds (HNO3 3.38e-5 Ha along the trajectory), so it
    predates the new code and is not a regression.
- **Anvil scheduler (Anvil session, 2026-11-05; Slurm 26.05.4, read from config/sacct/sprio, nothing changed):**
  - `gpu` and `gpu-debug` share nodes g[000-004,006-015] and have the same PriorityTier/JobFactor, so debug jobs get no
    priority boost. QOS `part-gpu`: MaxWall 2 days, MaxTRESPU gres/gpu=12. QOS `part-gpu-debug`: MaxWall 30 min,
    MaxJobsPU 1, MaxSubmitPU 2.
  - Priority is age only: Age weight 20000 (PriorityMaxAge 7 days), FairShare 0, Partition 750, QOS 500, JobSize 500.
    **Only 4 of a user's pending jobs accrue age at a time.** That was observed through `AccrueTime`: the user's 4 oldest
    had it set and the other 62 showed N/A with age 0. The limit doesn't appear in the `sacctmgr` qos/assoc output. As on
    Perlmutter, queueing deeper than a few jobs gains no priority.
    *Correction (same session): the limit is per ACCOUNT, not per user.* `scontrol show assoc_mgr flags=qos qos=gpu`
    shows `MaxJobsAccruePA=4` on job QOS `gpu`, which `gpu-debug` jobs also run under. So all chm260113-gpu members
    (x-sgerits is also in the account) share 4 accrue slots, and pending `gpu` jobs keep a debug job from accruing.
  - **2026-11-05 ~13:50: all 66 of the user's pending jobs were put on user hold** (`scontrol hold`, with the user's OK)
    so the gpu-debug tests of `build-gpu-eff-4fe71c77` have free accrue slots and backfill. Verified: `JobHeldUser`,
    priority 0, AccrueTime reset, account accrue count `4(0)`, submit times unchanged. **Release them when testing ends:**
    `scontrol release <ids>`, with the ids in `queue_logs/hold_2026-11-05.log` (also in `pending_2026-11-05.tsv`).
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
  - CPU: `make -j8` 67 s on acompile. ctest at 4 ranks x 4 threads (`srun --mpi=pmi2`, EPYC 7543) took 428 s (job 36008737).
    The `checkpoint` test's direct (singleton) `jdftx` start inside a batch job works.
  - GPU / gpu-managed: `make -j16` 123 s / 157 s on an `acpu` node (no GPU needed). `cuobjdump`: SASS sm_80, sm_89, sm_90 plus
    compute_90 PTX. ctest with one process on an A100 MIG 3g.20gb slice took 188 s / 236 s (jobs 36008744 / 36008745);
    `gpuInit: Found compatible cuda device 0 'NVIDIA A100-PCIE-40GB MIG 3g.20gb'`. Managed memory works on a MIG slice.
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
  "crawfish pseudopotential benchmark"). `build-cpu-v2thr-upstream-77f17c04` (threaded MKL, as the `cpu` channel's
  build; not promoted) dumps `AOmatrices`. Against SMAL's OpenBLAS + FFTW build of the same commit on the same HCN state:
  aoOverlap 1.75e-13 apart (SMAL vs SMAL: bit-identical), aoHamiltonian 3.6e-13 Eh dump-only and 1.5e-9 Eh after the SCF,
  F 3e-11 Ha, pair ipCOHP within 1e-6 eV: expect library-level roundoff across machines, not bit identity. Profiling
  builds print PROFILER / MEMUSAGE lines after `Done!`, so check `^Done!` anywhere, not the last line. Solvated SG15
  40/240 (CANDLE, 270^3 grid, H2O) with b1829b81 on 12 CPU threads: 38.2 GiB MaxRSS in the first solvated SCF (7 GB in
  vacuum; a 4-thread office probe was OOM-killed at 29 GB) and 108-403 s per solvated electronic iteration (two
  LinearPCM solves each) against ~12 s in vacuum. GBRV solvated H2O was ~20x faster on an A100 slice, so large solvated
  grids are likely cheaper on GPU (untested at this cutoff).

### mbook2019 (Ben's home CPU server: 2019 MacBook Pro 16", Ubuntu 26.04)

Verified 2026-11-05 by the Claude session on that machine; its system log is `~/SERVER_NOTES.md` there. Intel i9-9880H (8 cores /
16 threads, AVX2), 64 GB, no GPU. CPU package power capped at 45 W (sustained ~3.0 GHz, no thermal throttling). Single-node Slurm
25.11 (partition `main`, `SLURM_HINT=nomultithread` in `~/.bashrc`, cgroup core/memory limits), OpenMPI 5.0.10 with external PMIx:
`srun` launches MPI directly (`MpiDefault=pmix`).
- **Builds** (identical CMake caches, compared option by option): `~/software/jdftx` = upstream `b3c54e1d`;
  `~/software/jdftx-fork` = fork `efficiency_testing` `4839c10f` (CLAUDE.md protocol set up in `src/`). **Since 2026-11-05 the fork is the
  default** (`jdftx` on PATH, job template); the upstream build is kept for A/B (`JDFTX=~/software/jdftx/build/jdftx sbatch ...`). Ubuntu packages: gcc 15.2,
  CMake 4.2.3, OpenBLAS 0.3.32 (pthreads), FFTW 3.3.10, GSL 2.8, LibXC 5.2.3. No CompileNative (more nodes may be added).
  ```bash
  cmake -D CMAKE_BUILD_TYPE=Release -D EnableLibXC=yes -D CBLAS_LIBRARY=/usr/lib/x86_64-linux-gnu/libopenblas.so ../src/jdftx
  srun -n 1 -c 16 --hint=multithread make -j16      # 72 s
  ```
- **mbook2019 (now SMAL), 2026-11-14: production = `proj_efficiency_v2` `b1829b81`.** The machine was renamed to SMAL (hostname
  `smal`, Slurm cluster and node `smal`, Tailscale `smal`); the paths below are unchanged. New build in
  `~/software/jdftx-fork/build-proj_efficiency_v2-b1829b81`, built from a git worktree (`~/software/jdftx-fork/src-proj_efficiency_v2`,
  local branch `proj_efficiency_v2`) so the `efficiency_testing` source and its build `~/software/jdftx-fork/build` (4839c10f) stay
  intact as a rollback. Same CMake cache as before (all user-facing options compared identical), 71 s compile, 37 routine warnings.
  `~/software/jdftx-fork/prod` is a symlink to the production build; `jdftx` on PATH, the job template, `run-tests.sh` and
  `~/envs/build-pyjdftx.sh` default to it, so a future switch is one `ln -sfn`. Binaries keep an absolute RUNPATH to their own
  build dir, so build dirs must not be moved or renamed.
  ctest 11/11 (47/47 checks) threads-only and MPI. A/B against 4839c10f, back to back, 2 reps each (bench `v2` label): energies
  identical (Si 6e-15, Pt12 4e-11, Pt180 D3 2e-14 Ha), iteration counts identical, time per iteration within 1-2% (Si +1.4%,
  Pt12 -0.8%, D3 -0.5%), so the projection-caching generalization neither helps nor costs on these small CPU cases.
  **4839c10f does not contain the D3 heteronuclear C6 fix `b758dd5c`; `b1829b81` does** (`git merge-base --is-ancestor`). The
  homonuclear Pt180 D3 benchmark cannot show the difference.
  pyjdftx in the `dft` env still links 4839c10f until `~/envs/build-pyjdftx.sh` is re-run (the Claude session there was not
  allowed to run it; the user runs it). `CudaManagedMemory` builds make no sense here: everything it changes is behind
  `GPU_ENABLED`, and the machine has no NVIDIA GPU.
- **Two CMake pitfalls seen here:** (1) no build type means no `-O` (see the note under the Perlmutter recipe); (2) FindCBLAS picks
  `libgslcblas` (GSL's reference CBLAS) ahead of OpenBLAS. `CBLAS_LIBRARY` fixes it; checked with `LD_BIND_NOW=1 LD_DEBUG=bindings`
  that `cblas_zgemm` then binds to libopenblas.
- Binaries link with `RUNPATH` (Ubuntu's default), so an `LD_LIBRARY_PATH` would override the build's own `libjdftx.so`. None is set here.
- **Running:** always `OPENBLAS_NUM_THREADS=1`. JDFTx threads itself; with OpenBLAS threads = `-c`, one process ran 22 threads on 8 cores
  and was 25-36% slower. **MPI over states beats threads here** (bulk Si, PBE, GBRV, 8x8x8 k = 29 states, electronic-SCF, all 8 cores:
  1x8 23.1 s, 2x4 6.8 s, 4x2 4.5 s, 8x1 3.6 s). Job template `~/slurm-tests/jdftx-job-template.sh` (default `-n 4 -c 2`; `-n 1 -c 8`
  for one Gamma-only system or molecule). **Several molecules: run them side by side** (2 x `-c 4` gave 1.24x the throughput of
  1 x `-c 8` on solvated glycinate, 2026-11-06). Memory sets the limit: ~12.6 GB per solvated 20 Å box, ~3.8 GB gas phase.
- **Tests:** ctest 11/11 (47 checks) for both builds, threads-only (`-n 1 -c 8`) and MPI (`JDFTX_LAUNCH="srun -n %d -c 2"`).
- **`efficiency_testing` A/B** (4839c10f vs b3c54e1d, back to back, alternating order, 2 repetitions, otherwise idle machine; inputs and
  scripts in `~/software/jdftx-fork/bench/`; details in `efficiency_notes.md`, "mbook2019 CPU A/B"):

  | case | layout n×c | upstream | fork | change |
  |---|---|---|---|---|
  | bulk Si, GBRV, 29 states, electronic-minimize (13 iters both) | 4×2 | 0.151 s/iter | 0.113 s/iter | −25% per iter (−14% wall) |
  | Pt(111) 2x2x3, 12 atoms, 144 bands, 216 projectors, 4 states, Fermi 0.01 (22 iters both) | 4×2 | 2.91 s/iter | 2.52 s/iter | −13% per iter (−9% wall) |
  | D3, 180-atom Pt(111) 6x6x5 slab, lj-override 105.83544 + ionic-minimize 1 (13 D3 calls) | 1×8 | 36.0 s/call | 0.038 s/call | ~950x |

  Energies agree to 8e-15 Ha (Si), 5e-11 Ha (Pt) and 3e-13 Ha (D3), with the same iteration counts. These systems are small and the
  hardware differs, so the per-iteration gains are not directly comparable with the 27% for the 218-atom slab on Perlmutter GPUs.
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
  - *Unexplained, here only:* at 1x8 (one process, 8 threads) pyjdftx ran 18 s against the CLI's 23 s on the same input (3 reps each,
    0.71 vs 0.96 s per SCF cycle, 5x fewer minor page faults). At 4x2 the two are the same. Ruled out: library binding (LD_DEBUG), the
    env's libstdc++, the MPI thread level and the glibc mmap threshold. On this 2-atom cell 1x2 (9.4 s) is also faster than 1x8, so
    threading overhead dominates tiny systems. *2026-11-06:* not seen on molecules: on glycinate (gas and solvated) pyjdftx = CLI
    to <1% with the same page-fault counts, so it only matters for tiny cells.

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

## Branch notes: atomic-orbital overlap and Hamiltonian dumps (`lowdin_dumps`)

Written by the Mac (arm64) session, 2026-11-13; all tests CPU-only on the Mac, none on GPU yet.
- Branched from `proj_efficiency_v2` at `b1829b81`, since it uses that branch's cached `ColumnBundle::projections()` and
  `dotO`. The user committed and pushed it as `98b5cd4b` (2026-11-13), with the variable named `Lowdin`. On 2026-11-16
  it was renamed `AO` (`DumpAO`, "AO", description without "for Lowdin orthonormalization"), uncommitted: S and H are
  plain non-orthogonal AO-basis matrices, and Löwdin (S^-1/2 H S^-1/2), Mulliken/LOBSTER-style (H c = ε S c) and
  projected-Wannier analyses all use the same two files. The rename gives byte-identical aoOverlap and aoHamiltonian
  to within thread noise (≤3e-15), and `Lowdin` is rejected at parsing. Files: `electronic/Dump.{h,cpp}`, `commands/dump.cpp`.
- `dump <freq> AO` writes `aoOverlap` = ⟨φ|O|φ⟩ (`dotO`) and `aoHamiltonian` = ⟨φ|H|φ⟩ through `eInfo.write`:
  complex128, one column-major nOrbitals×nOrbitals matrix per state, states in order, orbitals in BandProjections order
  and phase (no i^l). H comes from a static `subspaceHamiltonian` in `Dump.cpp`, with the terms of
  `ElecVars::applyHamiltonian` in the same order: Vscloc, augmentation, meta-GGA Vtau, DFT+U, kinetic, nonlocal.
  Exact exchange is left out, with a warning. The files are byte-compatible with the earlier crawfish patch
  (`~/Desktop/jdftx_crawfish_edits`, `band-projection-params ... aoMatrices`), which lacked +U and meta-GGA.
- Tests: `~/Desktop/jdftx_hold/lowdin_dumps_tests/` (`run_tests.sh`, `compare.py`, `results.txt`). NH4+ in CANDLE
  (USPP, z-spin), fcc Ni with +U, fcc Ni vector-spin, Si with mgga-TPSS (SG15). The test-only build adds
  `subspaceHamiltonian(C) == Hsub` and matches to 0 to 9e-16 Eh. Compared with the crawfish patch: S agrees to 3e-14,
  and H too where both contain the same terms. Ortho BandProjections = S^-1/2 × full-O projections to print
  precision. np=2 = np=1 to 4e-14 except for vector-spin (next bullet). ctest 11/11.
- **Open bug at `e81d53b0` (Mac, 2026-11-16; the rename is committed as `e81d53b0`): aoHamiltonian can miss the
  ultrasoft augmentation term.** `subspaceHamiltonian` calls `augmentDensitySphericalGrad`, which reads
  `SpeciesInfo::E_nAug`. That is only current after `augmentDensityGridGrad(Vscloc)`; `calcDensity()` zeroes it and
  spatial-weight DOS overwrites it. All earlier tests used `dump End` (or dump-only), where it is current. Wrong by
  2.8 Eh (fcc Ni, GBRV) in two cases: `dump Electronic AO` under `electronic-scf`, and `dump End AO` after
  `dump Ionic FermiDensity` (also EresolvedDensity, SIC, spatial DOS at Ionic). `dump Init AO` is rejected at parsing.
  Fix (committed by the user as `1d78ef13`, 2026-11-16; rechecked with the rebuilt branch build): one line `iInfo.augmentDensityGridGrad(eVars.Vscloc);` before the state loop of
  the AO block (collective, so not inside the per-state function). With it both cases agree with `dump End` to SCF
  convergence (4e-6) and a fixed-state dump-only H is unchanged (2e-15). Tested alternative: drop
  `subspaceHamiltonian` and swap psi into `eVars.C[q]` around `applyHamiltonian(q, eye, Hpsi, ener, true, false)`, as
  BandDavidson does (same H to 4e-15; +8/−25 lines; would include exact exchange in fixed-H runs, untested).
  Evidence and both patches: `lowdin_dumps_tests/stale_aug/` (`run.sh`, `compare.py`, `results.txt`).
  *Mac, 2026-11-16 (later):* that alternative is in the Mac working tree, uncommitted on `1d78ef13`, for the user to
  review (+6/−24 lines); whether it stays is the user's call. Cost, from a test-only build that computes H both ways
  in one process (8 threads, two passes per state): bit-identical H; H part +20% on the 12-atom MnO2 bench slab
  (16 states, 84 orbitals: 0.66 → 0.80 s in total, against 2.7 s per ElecMinimize iteration), +11% on NH4+ in a
  37.8 bohr box, +16% to +73% on the tiny Ni/Si cells (≤14 ms). The extra work is `projectGrad` (V·HVdagC) and the
  KE trace; peak memory is the same by the code (three nOrbitals × nbasis arrays in both). The working-tree build
  reproduces the 2026-11-13 reference dumps to ≤2e-14 Eh (USPP + fluid, +U, vector-spin, meta-GGA). In fixed-H hybrid
  runs `applyHamiltonian` adds the ACE exchange, which is only exact within the span of the bands, so the warning
  text would be wrong there (read from the code, not run). Evidence: `lowdin_dumps_tests/reuse_cost/` (`run.sh`,
  `check.py`, `timing_build.patch`, `results.txt`).
  *Mac, 2026-11-16 (evening):* **the user chose the static `subspaceHamiltonian` (`1d78ef13`); the reuse variant was
  dropped** and the working tree is clean (the variant survives as `stale_aug/reuse_applyHamiltonian.patch`). Extra
  cost of the reuse variant against one ElecMinimize iteration, both from one process (full minimization, then
  `dump End AO`, 8 threads; `reuse_cost/iter_cost.sh`, `iter_cost.py`, `iter_cost.txt`): MnO2 slab +0.14 s = 4.9% of a
  2.85 s iteration; NH4+ in CANDLE +0.024 s = 0.2% of an 11.2 s solvated iteration (1.3% of a 1.8 s vacuum one);
  fcc Ni +U 11%, Ni vector-spin 7%, Si mGGA 4% (all ≤14 ms). Paid once per dump, not per iteration.
  *Mac, 2026-11-16 (night):* **reversed: Shankar prefers the `applyHamiltonian` route, so the user asked for the
  switch.** It is in the Mac working tree, uncommitted on `1d78ef13` (`Dump.cpp` +9/−25, `commands/dump.cpp` 1 line;
  copy in `reuse_cost/applyHamiltonian_on_1d78ef13.patch`): `subspaceHamiltonian` is gone, the refresh line stays.
  Checked with the rebuilt branch build: reference dumps reproduced to ≤2e-14 Eh (MnO2 8e-13), the stale-`E_nAug`
  cases still right, np=2 = np=1 to 2e-14 (Ni +U) and 4e-13 (MnO2); Ni vector-spin differs by 6e-3 at np=2, which is
  the upstream XC bug below. New behaviour, run on Si PBE0 (SG15): in a fixed-H run (`fix-electron-potential`) H now
  contains the ACE exchange (up to 0.23 Eh, negative definite as expected), so the warning and the `dump` doc text
  say so; in total-energy runs H still has no exact exchange. Script and output: `reuse_cost/mpi_exx.sh`, `mpi_exx.txt`.
  The user committed that as `0017864d`. *Mac, 2026-11-16 (later still):* at the user's request the variable `AO` is
  split into **`AtomicOverlap`** (aoOverlap) and **`AtomicHamiltonian`** (aoHamiltonian), each dumped on its own; file
  names and formats are unchanged, and `AO` is now rejected at parsing. Uncommitted on `0017864d` (`Dump.h`, `Dump.cpp`,
  `commands/dump.cpp`). Dumps identical to before (S byte-identical, H to 4e-15), all checks above rerun and passing.
  The test scripts take `AO=AO` in the environment for builds from before the split.
  *Mac, 2026-12-07:* **merged back into one variable, `AOmatrices`** (Shankar's review request, the user agreed):
  `dump <freq> AOmatrices` writes both aoOverlap and aoHamiltonian (names and formats unchanged) from one branch in
  `Dump.cpp` with one orbital build per state; `AtomicOverlap`, `AtomicHamiltonian` and `AO` are rejected at parsing.
  Uncommitted on `3819c5e8`. Rebuilt branch build vs the 2026-11-13 reference dumps (NH4+ CANDLE, Ni +U, Ni vector-spin,
  Si mGGA; np 1 and 2): S and H within 3.4e-14, except Ni vector-spin H at np=2 (6e-3, the upstream XC bug below).
  Script and output: `lowdin_dumps_tests/merged_aomatrices/` (`run.sh`, `results.txt`). Inputs written for `9b3e4f56`
  builds (`dump End AtomicOverlap AtomicHamiltonian`, e.g. in research `crawfish/anl/`) need `AOmatrices` once their
  build is rebuilt from the merged code; `crawfish_all`'s `crystal-orbital` still expands to `AO`.
- Band-sum convergence (Mac, 2026-11-13; `lowdin_dumps_tests/band_convergence/`: `run.sh`, `convergence.py`,
  `summary.txt`, `convergence.png`). With elec-n-bands = nbasis (start from `wavefunction read` of C = I/sqrt(detR);
  LCAO and the bandwidth-limited random start are numerically singular there), ortho band sums equal I and
  S^-1/2 H S^-1/2 to the 7-decimal BandProjections floor (≤3e-7). That holds for N2 with USPP and norm-conserving
  pseudopotentials and for Ni +U at k≠0, and crawfish's band-space bond ICOHP reaches the exact-Löwdin value. Non-ortho
  band sums converge to S and H only for norm-conserving. For USPP they stop 0.03-0.25 away, because non-ortho
  projections use the single-centre `OpsiRadial`; that is what the old patch's `fullO` changed, and it is not on the
  branch. N2 ICOHP is at 0.76-0.79 of exact with 8-80 bands in a 24.6 bohr box (0.01-0.13% of nbasis), and ≥0.95
  only past ~5-20% of nbasis (*Mac, 2026-11-14: the controlling variable is the absolute band count, not the fraction of
  nbasis, at least for the cutoff; see the 20 Ha series in the next bullet*). Separate upstream crash seen there (also at `bea9f45f`): `basis single` aborts at exit
  with a double free in `Basis::~Basis`, even for a dry run.
- Separate runs per band count (Mac, 2026-11-13; `lowdin_dumps_tests/band_series/`: `run.sh`, `analyze.py`, `plot.py`,
  `summary.txt`, `convergence.png`). N2 USPP, 8 bohr, 10 Ha, elec-n-bands = 6 (fewest allowed with smearing) to 751 =
  nbasis in 10 steps, random orthonormal start, `converge-empty-states yes` with `elec-eigen-algo CG` (Davidson refuses
  2·nBands > nbasis). Each run's Löwdin-basis errors equal those of the lowest nb bands of the 751-band run to 3 digits
  (eigenvalues within 1e-5 Eh), so the prefix analysis above stands, provided empty states are converged: without
  that, they were 0.01-0.03 Eh RMS off (the `|deigs|` printed by converge-empty-states). Overlap error 0.50 → 4.5e-3 →
  1.5e-7, H 0.59 → 3.0e-2 → 1.6e-7 at 6 / 89 / 751 bands; ICOHP −0.80 / −1.157 / −1.169 (exact −1.169).
  20 Ha series (Mac, 2026-11-14; `band_series/e20/`, same scripts with the directory as argument, 2109 plane waves,
  6 to 2109 bands, ~1.5 h at 16 threads): the same agreement with the complete run's prefix. At equal absolute band
  count the two cutoffs nearly coincide (H error 2.8e-2 / 3.3e-2 at 100 bands, 6.6e-3 / 9.1e-3 at 200, 10 / 20 Ha),
  while at equal fraction of nbasis 20 Ha is ~7x better. So the bands needed are set by the energy window above the
  orbitals, which a higher cutoff does not move; at fixed cutoff nbasis scales with volume, which is why the box-size
  cases looked fraction-controlled. Raw USPP H grows with nb at 20 Ha (0.02 → 0.14), unlike S (~0.025).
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

## Branch notes: electronic minimizer efficiency (`efficiency_testing`)

Rationale, tests and A/B timings are in `efficiency_notes.md` on that branch (patches in `efficiency_patches/`).
Merged with upstream through b3c54e1d (2026-10-26). Code changes: projection reuse (below; ctest 11/11 on CPU and
GPU, upstream merge checks in `efficiency_notes.md`) and the DFT-D3 pair-sum rewrite `a37d055f` (2026-10-28; see
"DFT-D3 speedup" below). `efficiency_notes.md` also has a 2026-10-28 survey of further candidates (`nAugmentGrad_gpu`
launch overhead, skipping the XC MPI split on GPU, batched FFTs, Cholesky step irreversibility); none are in the code yet.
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

Full tables and discussion: "GPU results" in `efficiency_notes.md` on `efficiency_testing` (commit `f4466321`).
- **Builds** (Perlmutter recipe, cuSolver on, CudaAwareMPI, profiling): base `54315e95` (master), p1 `bd608a26`,
  p12 `fe9df38d`.
  - They live in `/pscratch/sd/b/beri9208/claude_scratch/efficiency_gpu/build-*`. Raw outputs are in `.../efficiency_gpu/runs/{A,B,C}_{base,p1,p12}/`,
    together with `analyze.py`, `analyzeC.py` and `job.sh` in the parent directory.
  - The jobs unload `jdftx/gpu` (the user's profile loads it and it puts the shared m4025 build on the paths) and load only its
    dependencies. Every run had `SYNC_OK` and `ldd` showed each build's own library.
- **System and layout:** the production Ni_B p07V slab (218 atoms, nBands 1528, 4 states), restarted from its final state
  files at the `in` positions. 1 node, 4 A100-80GB, `-c 32 --ntasks-per-node=4 --gpus-per-task=1 --gpu-bind=none`, account
  `m5414_g`.
- **GPU regression suite:** 11/11 for both p12 and base.

| Test | base | p1 | p12 |
|---|---|---|---|
| A: s/iter (20 iters) | 16.42 | 11.87 (−27.7%) | 11.96 (−27.2%) |
| A: max \|G−G_base\| | — | 2.5e-10 Ha | 0.14 → 7e-5 Ha (different path) |
| A: Y1^Y2 / Y*M / augmentOverlap calls | 569 / 625 / 336 | 325 / 297 / 8 | 325 / 297 / 8 |
| A: MEMUSAGE total | 42.43 GiB | 35.81 GiB | 35.81 GiB |
| B: iters, stop | 52, roundoff | 52, roundoff | 60, roundoff |
| B: "Step increased G" n, max | 9, 2.1e-7 | 9, 2.0e-7 | 12, 4.4e-7 |
| B: iters after \|G−Gf\|<1e-6 | 9 | 9 | 12 |
| C: ElecMin iters (4 ionic steps) | 216 (6 minimizations) | 191 (5) | 231 (5) |
| C: wall time | 76.5 min | 50.6 min | 64.6 min |
| C: "Step increased G" events | 45 | 38 | 82 |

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

**Next steps:**
1. Rerun B_p1 with `fluid-minimize knormThreshold 1e-14` (and 1e-9). If the floor scales with the threshold, it is the fluid.
   About 15 min each in debug.
2. Then use a looser stop for 1e4-Ha systems (`energyDiffThreshold` about 1e-7) to cut the tail.
3. Try p1 for the 255-atom Ni_B adsorbates on 40GB nodes (45.4 GiB on base, so about 39 GiB expected).
4. Production builds: change 1 on top of master, without change 2. Done 2026-10-26 for `74dd6931`
   (`~/jdftx_compile_test/ben/build-gpu-{,managed-}eff-74dd6931`, validated against the `54315e95` builds); builds of the
   branch tip `4fe71c77` (adds the D3 speedup) are still pending there, see below.
5. The 9 `wfns` copies were deleted on 2026-10-26 (with the user's OK). The run directories keep `in`, `out`, the small state files and `run_info.txt` (502 MB). A rerun needs `wfns` copied again from the production directory.

#### DFT-D3 speedup `a37d055f` (GPU results, Perlmutter, 2026-10-29)

`a37d055f` (branch tip `4fe71c77`) rewrites the pair sums in `VanDerWaalsD3.cpp` only (header unchanged): C6
interpolation weights computed once per atom and contracted on plain arrays instead of three tiny matrix products per
ordered atom pair (on GPU each was a cuBLAS call with transfers), neighbor cells listed once per call, threads split the
first atom of each pair, integer powers instead of `std::pow`. The heteronuclear C6 indexing bug in `getPairParams` is
kept on purpose (marked TODO) so results are unchanged. Tested with the lj-override method ("Testing and benchmarking the
van der Waals module" above) in the production layout (4 ranks × 32 threads, 1 A100 each, `JDFTX_GPU_SYNC_MPI=1`,
`JDFTX_MEMPOOL_SIZE=36000`): old = the `74dd6931` production builds, new = `4fe71c77` built with the same recipes (CMake
cache identical), run back to back on the same node. Workspace `/pscratch/sd/b/beri9208/claude_scratch/eff_d3/`
(README with results, `build.sh`, `inputs/gen_vdw_input.py`, `job_vdw.sh`, `job_e2e.sh`, `compare.py`, outputs in
`runs/`, Slurm logs in `logs/`); debug jobs 60503563, 60503565, 60503566. Full write-up with setup details:
"DFT-D3 speedup `a37d055f`: Perlmutter GPU results" at the end of `efficiency_notes.md` (`efficiency_testing`).

| case (D3BJ unless noted) | managed build, 40GB node: old → new | default build, 80GB node: old → new |
|---|---|---|
| 224-atom slab, `ionic-minimize nIterations 1` (13 D3 calls) | 41.3 → 0.26 s/call | 19.3 → 0.20 s/call |
| 255-atom slab, `ionic-minimize nIterations 1` (5 calls) | 53.4 → 0.29 s | 24.9 → 0.25 s (3.1 s with 1 thread/rank) |
| 224-atom slab, `lattice-minimize nIterations 1` (stress) | | 19.6 → 0.23 s |
| 224-atom slab, D3 zero damping | | 19.1 → 0.22 s |
| NO3H molecule, D3 | | 0.028 → 0.014 s |

Old and new agree to ≤5e-15 Ha (energy, EvdW) and ≤1e-14 Ha/bohr (forces); stress and coordination numbers are identical.

End-to-end on the production configuration (40GB node, managed builds, production env and `in` of the 224-atom
`Ni_B/CH2COO/p07V/Mn_Mn-O_O-bi` run, 10 ElecMinimize iterations with `energyDiffThreshold 0` from its state files),
current `$JDFTx_GPU` `build-gpu-managed-54315e95` vs managed `4fe71c77`: 30.0 → 19.2 s/iter (−36%), D3 42.3 → 0.27 s per
call, MEMUSAGE total 42.96 → 36.26 GB per GPU, same trajectory (identical step events; G within 5e-8 Ha after 10
iterations, final forces within 4e-7 Ha/bohr). In the current production runs (224–228-atom slabs, PBE+U+D3BJ+CANDLE,
`ionic-minimize`, 5 h jobs) ElecMinimize is ~83% of wall time at ~35 s/iter and D3 (14–20 calls × ~40 s) ~4%, so
switching the primary build from `managed-54315e95` to a `4fe71c77` build should cut wall time per ionic step by about
a third (~1.5× throughput); about 5 points of that are the D3 change, the rest projection reuse.

Status 2026-10-29: `~/.jdft.bashrc` still points `$JDFTx_GPU` at `build-gpu-managed-54315e95` (only the user can edit
that file). The `4fe71c77` builds exist only on scratch (`eff_d3/build-gpu-{,managed-}4fe71c77`); production copies in
`~/jdftx_compile_test/ben` are not made yet. Open question: whether the non-managed build now fits these slabs on 40GB
nodes (peak 36.3 GB with projection reuse; the default build did 11.9 s/iter on the 218-atom slab on 80GB in Test A, vs
19.2 s/iter managed on 40GB here, so it could be much faster if the cache does not push it over 40 GB). Untested.

Status 2026-11-03 (Perlmutter): resolved. The `4fe71c77` builds were copied to `~/jdftx_compile_test/ben/build-gpu-{,managed-}eff-4fe71c77`
(each with `run_env.sh` and `BUILD_INFO`) and promoted to the `managed` and `default` channels on 2026-10-29 14:40; production jobs
pick them up through perlStuff's `jdftx_channel.py` ("Perlmutter production builds and channels" above), so `~/.jdft.bashrc` no
longer matters for new `psubmit.sh` files. The open question is answered: the non-managed build does NOT fit the 219-266-atom
adsorbate slabs on 40GB nodes (peak ~45 GiB/GPU, OOM); managed `4fe71c77` runs them there at 18.3 s/iter (220-228 atoms) and
~25 s/iter (242-266 atoms) in restart runs, ~1.55x slower than `default` on 80GB, and 24 such 5 h jobs ran on 2026-11-01/02
without an OOM. Queue wait decides: 40GB 3-5 h jobs ~24 h vs 80GB ~214 h median on 2026-11-02/03.

## Branch notes: analytic orbital forces (`analytic_dof`)

Mac (arm64) session, 2026-12-17 (team lead + advisor + two coders + tester). **Local only: never pushed, never sent
upstream** (user: "These changes will not be requested for upstream"). Gives the dynamic orbital force d eps_n/dx of each
Kohn-Sham level from one `perturb-ion` linear-response solve (explicit pseudopotential term + self-consistent Hxc
response, -eps dS for ultrasoft), for the crawfish DOF benchmark (`~/vs/research/crawfish/anl/dof_papers/analytic_dof/`).
- Branches (one repo): `analytic_dof` **b2a59f5a** since 2026-12-27 (fast-forward to `analytic_dof_fcempty`, user:
  "Merge + warning", after the empty-band round: ce215de4 + 93e86fc4 (force column with empty bands and open shells) +
  ae619cf2 (gauge block of dC removed) + b2a59f5a (true-residual warning); perturb/ and the command doc only; local only,
  never pushed; worktree `~/Desktop/jdftx_hold/jdftx_analytic_dof_fcempty`, Mac build `build_analytic_dof_fcwarn_claude`
  with `jdftx` and `phonon`; force-column bullet below). Before: **ce215de4** since 2026-12-26 (fast-forward to `analytic_dof_scfend`, user:
  "Merge locally", after the crawfish orbital-Jacobian campaign finished: b09c422e + 709c3bb4 and 9e08a840 (static
  orbital forces) + c84f29d9 (end-of-SCF fix) + ce215de4 (hybrid repair); local only, never pushed; Mac build
  `build_analytic_dof_scfend_claude`, `jdftx` only; the crawfish harness regressions were rerun on it 2026-12-26 and pass: Si, c-BN, +U and the static
  c-BN case print the stored tables digit for digit, LinearPCM 1e-9, z-spin O2 crystal with empty bands 1.2e-7,
  N2 / O2 / CO against b09c422e <= 8.2e-7 Ha/bohr (O2's top empty band; filled levels <= 3.8e-8); crawfish
  `anl/dof_papers/analytic_dof/static_round_2026-12-24/lead_merged_regress.py`). Before:
  **b09c422e** (2026-12-24, force-constant column: fast-forward to `analytic_dof_fc`,
  worktree `~/Desktop/jdftx_hold/jdftx_analytic_dof_fc`, Mac build `build_analytic_dof_fc_claude` with `jdftx` and `phonon`)
  = 1f3e5a83 + 13974670 (column), fcccdb14 (Richardson option), b09c422e (empty-band refusal). 1f3e5a83 (2026-12-23, GPU round: fast-forward to `analytic_dof_gpu`'s fix of
  a GPU use-after-free in the delta_n diagnostic; worktree `~/Desktop/jdftx_hold/jdftx_analytic_dof_gpu`, Mac build
  `build_analytic_dof_gpu_claude`) = 63dfb7f5 + that fix. 63dfb7f5 (2026-12-23, debug round: fast-forward to the
  print-only delta_n diagnostic, `analytic_dof_fix`'s 63dfb7f5 = the tree of `analytic_dof_debug_b`'s 62f701bb) =
  8d4c26b5 + that diagnostic. The debug branches are kept, local only:
  - `analytic_dof_debug_a` a20b2c2c (+ the `DVparts` dump);
  - `analytic_dof_debug_b` c35f9505 (+ env `JDFTX_SPIN_NCUT` / `JDFTX_NOSPIN_NCUT` test knobs);
  - `analytic_dof_fix` 5fcfb01b (kernel caps = SCF cap; NOT merged, see "Debug round").
  Each has a worktree `~/Desktop/jdftx_hold/jdftx_analytic_dof_{debug_a,debug_b,fix}` and a build
  `build_analytic_dof_{debug_a,debug_b,fix}_claude`. 8d4c26b5 (2026-12-22, smearing item: fast-forward to
  `analytic_dof_smear_b`'s e3c2be5e, merge c9fb956e of `analytic_dof_smear_a` bf4aebd4, then ffd91f14, 889b4e7f,
  8d4c26b5) = 06ba7000 + the smearing commits (below); 06ba7000 (2026-12-19, fluids item: fast-forward to 69c9e369, the merge of
  `analytic_dof_fluid_b` (spin kernel) with `analytic_dof_fluid_a` 5e0cbf8c, then a merge of `analytic_dof_fluid_a`
  4bd68c85) = 636303ea + the fluid and spin-kernel commits (below); 636303ea (+U item, fast-forward of
  `analytic_dof_plusU_b`, which merged `analytic_dof_plusU_a`) = 417b5410 + the +U commits (below); 417b5410 (k-points item, fast-forward of
  `analytic_dof_kpts_a`) = d8b44c2e + 4 commits (below);
  d8b44c2e = upstream master 34880607 + `analytic_dof_a` (output and multi-atom modes;
  d8b44c2e adds the Isolated + embed fix, the empty-band check and |deps| degeneracy grouping) + `analytic_dof_b` (6492589f,
  z-spin and empty bands). Worktrees `~/Desktop/jdftx_hold/jdftx_analytic_dof` (now at 63dfb7f5), `..._a`, `..._b`,
  `..._kpts_a`, `..._plusU_a` (832245ac), `..._plusU_b` (636303ea), `..._fluid_a` (4bd68c85), `..._fluid_b` (69c9e369),
  `..._smear_a` (8d4c26b5), `..._smear_b` (889b4e7f) (`..._kpts_b` and its empty branch were removed); builds
  `build_analytic_dof_smear_claude` (8d4c26b5, banner prints 8d4c26b5: the current build; the coder builds
  `build_analytic_dof_smear_{a,b}_claude` were deleted), `build_analytic_dof_fluid_claude` (the 06ba7000 reference; never
  rebuild it; its coder builds `build_analytic_dof_fluid_{a,a2,b}_claude` were deleted),
  `build_analytic_dof_plusU_claude` (the 636303ea reference; never rebuild it; its coder builds
  `build_analytic_dof_plusU_{a,b}_claude` were deleted), `build_analytic_dof_kpts_claude` (the 417b5410 reference,
  banner 417b5410; never rebuild it), `build_analytic_dof_claude` (kept as the d8b44c2e reference; library relinked
  at d8b44c2e on 2026-12-17 22:14 EST, but its banner still prints the configure-time hash 3da8a26e; never rebuild it: its
  source worktree has moved on), `build_analytic_dof_{a,b}_claude`; untouched baseline `jdftx_upstream_34880607` /
  `build_upstream_34880607_claude`.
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
- Full 3N Jacobian (2026-12-23, crawfish `analytic_dof/jacobian.py`): one restart per atom and Cartesian direction from
  one stored state (`initial-state` skips the SCF, so every run has the same C), J = dEpsDiag (the sorted dEps column is
  not linear inside a degenerate set); a mode = contract dHpert / dOpert, then block M_mn = dH_mn - (eps_m+eps_n)/2 dO_mn
  per set. Checked on CO, CH2O, NH3 (GBRV, SG15): J entries to 1e-7 Ha/bohr at residualTol 1e-7. 8d4c26b5's no-spin
  XC-kernel cap (1e-9 -> 1e-12) moves occupied dEps of ultrasoft molecules in vacuum by up to 2.8e-6 Ha/bohr
  (1.4e-4 eV/Å; R1 CO measured with `JDFTX_NOSPIN_NCUT=1e-9` on debug_b: back to the stored run to 1.75e-9); SG15 <= 7.7e-8.
- Force-constant column, `perturb-force-column <h> [<richardson>=no]` (2026-12-24, b09c422e; crawfish `jacobian.py k`):
  after a `perturb-ion` solve, d(dE/dx)/ds in Ha/bohr^2 per unit of the perturb-ion vectors (Cartesian), printed as
  `dForce` rows and dumped to `$VAR.dForce` (float64, atoms in species order x 3). Central difference of the forces at
  x +- h*mode with C +- h*(dC + the mode's ultrasoft dCatom), no SCF, in `PerturbationSolver::forceColumn`, which upstream
  phonon's `dr > 0` route (`SpringConstant::getPhononMatrixColumn`) now calls too (same column to 4.6e-10 on GBRV CO).
  - Each displaced point is rotated to the Hsub eigenbasis within each run of equal fillings (`setEigenvectors(true)`,
    bands kept in their slots), with no energy evaluation after it: `IonInfo.cpp:305` takes Hsub_eigs as the ultrasoft
    overlap force's Lagrange multipliers, and without the rotation upstream's route was O(1) wrong on ultrasoft atoms
    (GBRV CO 0.057 Ha/bohr^2). b09c422e re-evaluated the energy after its rotation, which re-diagonalized the whole Hsub
    and gave the filled slots full-matrix eigenvalues there: the only way empty bands reached the column (dC and dCatom
    have exactly zero empty columns).
  - **Empty bands and open shells (z-spin, integer fillings) work since 93e86fc4** (merged 2026-12-27, crawfish
    `analytic_dof/fc_empty_round_2026-12-26/`). Stops (`die_alone`) when a state has a filled band above an empty one
    (z-spin open shell in a phonon supercell > 1, a fillings file with a hole). At residualTol 1e-7: GBRV CO 8 vs 5 bands
    1.3e-8, SG15 2.8e-9 Ha/bohr^2; the O2 triplet passes on SG15 (|K - K^T| 1.2e-9, axial symmetry 5e-7) and on GBRV
    but axial symmetry 4.4e-4, which GBRV's own SCF forces break the same way.
  - **Keep residualTol at 1e-7 with empty bands.** At 1e-9 MINRES reports its tolerance while the true residual climbs to
    1.3-8.4e-6 (300 iterations against 39) and the solve grows dC's gauge block (C^O dC inside the filled bands, 125
    against 0.24); the column takes O(h^2 |A|^2) from it, 0.077 Ha/bohr^2 on GBRV CO. ae619cf2 removes that block before
    displacing (0.077 -> 5.9e-6; all-filled columns move by <= 2.4e-7, the same h^2 term, so they differ from b09c422e's
    by that much); dEps of such a solve are off too (5.2e-7 Ha/bohr). b2a59f5a prints `WARNING: perturb-force-column:
    ...` when the true residual is above 2e-7 (runs at 1e-7 end at <= 7.3e-8); phonon's route has no warning. Cause of
    the drift not isolated.
  - Refused: smearing, fluids, other or non-perturb-ion perturbations, non-integer fillings. Not tried: k-points, +U, MPI.
  - Use h 1e-3 bohr. Norm-conserving: `richardson yes`, (4 K(h/2) - K(h))/3 (SG15 40 Ha: plain h 1e-3 carries a clean h^2
    term of the straight C + h dC path, ~290 Ha/bohr^4 x h^2 on O's on-site elements; Richardson leaves 1e-9). GBRV: plain
    (Richardson adds scatter; its SCF forces are rough at 1e-4 off-site and 1e-3 on-site transverse).
  - Cost: +10 s on a ~60 s CO restart (Richardson +20 s). Checked on CO, CH2O, NH3: SG15 |K - K^T| <= 2.4e-7, GBRV columns
    meet same-step SCF central differences to 1e-4, frequencies agree with JDFTx vibrations within their FD error.
- **Static orbital forces, `perturb-static [<only>=no]` (2026-12-24, branch `analytic_dof_static` 9e08a840 = b09c422e +
  709c3bb4 + 9e08a840; local only, NOT merged into `analytic_dof`).** What the user meant by "analytical" orbital forces:
  the band split of the Hellmann-Feynman force (Bader, Henneker & Cade 1967; "static" in Averill & Painter 1986), not
  the dynamic d eps/dx above. Worktree `~/Desktop/jdftx_hold/jdftx_analytic_dof_static`, Mac build
  `build_analytic_dof_static_claude` (banner prints b09c422e; it is 9e08a840; never rebuild it), bundle on top of
  1f3e5a83 `~/Desktop/jdftx_hold/analytic_dof_static_handoff/analytic_dof_static_9e08a840.bundle`. Spec with the
  expression term by term: crawfish `analytic_dof/static_round_2026-12-24/SPEC.md`; harness `analytic_dof/static.py`.
  - Definition: static_n = <psi_n| dH/ds at FIXED Vscloc and fixed U_rhoAtom |psi_n> - eps_n <psi_n| dS/ds |psi_n> =
    the slope of eps_n when the atoms move and the Hartree + XC (+ fluid) potential stays frozen. In code: a second
    `dHtau(..., staticOnly = true)` with `dVsclocStatic = Jdag(O(dVlocpsTau))` and its own `E_nAug`, without the four
    response pieces (Hxc kernel on the moved augmentation density, fluid response, XC kernel on the moved partial
    core, change of U_rhoAtom). For norm-conserving atoms with no partial core, fluid or +U it equals `CdagdHCatom`.
  - Input: `perturb-static` beside one commensurate `perturb-ion` mode and no other perturbation (else it dies).
    `perturb-static yes` returns before the MINRES solve (no dEps table or files; refused with `perturb-force-column`).
    Add `debug Forces`: without it forceNL is not printed and sum rule A cannot be checked.
  - Output. Before the solve: the total-force block and a `forceLocElec` block (the orbital part of forceLoc; the
    run calls `ionicEnergyAndGrad` itself). After the dEps table: `dEpsStatic <q> <band> <eps> <static> <staticDiag>
    <-eps*dO_nn>` rows (their own table, so dEps parsers are untouched; static = block eigenvalues inside degenerate
    sets, as dEps) and `Static sum rule: sum w f staticDiag = ..., -F.mode = ..., remainder = ..., -forceLocElec.mode
    = ..., electrons = ...`. Files `$VAR.dEpsStatic` (layout of dEps), `$VAR.dHstatic` (layout of dHpert, without
    -eps dO), `$VAR.dOpert`. Units: Ha per unit of the perturb-ion vectors.
  - Sum rules: (A) sum_q w_q sum_n f staticDiag = -(forceLocElec + forceNL).mode; (B) -F.mode = that sum + remainder,
    the remainder holding Ewald, D3, partial-core and fluid force terms (never spread over levels). B is an identity of
    the printed line; A is the check. Bonding verdict (user): sign of the cohesive value c_n = static_n + remainder /
    N_electrons, never of raw static.
  - Validated (crawfish `static_tests*.csv`, 1162 rows; Mac): against a frozen-potential finite difference
    (`fix-electron-potential` on Vscloc(x0) + dV (Vlocps(x0 +- h) - Vlocps(x0)), Richardson of 0.005 / 0.01 bohr) on the
    32 stored tags of the 15 priority molecules, GBRV and SG15, closed shells and z-spin with empty bands: <= 2.5e-7
    Ha/bohr (the stored states' SCF residual; 4e-9 from a re-converged N2). A <= 8.5e-11. One-atom passes contracted
    (`jacobian.mode_deps` on dHstatic / dOpert) = the mode's own run to 4e-11. `yes` = full run to 1.5e-14 in the
    tables and dHstatic's diagonal. No command: byte-identical to b09c422e on small-box c-BN GBRV. A only (no FD):
    Si and c-BN at k-points with and without symmetries, +U, GLSSA13, CANDLE + ions, Fermi smearing, bcc Fe2 z-spin +
    k-points + smearing + U; np 2 = np 1 to 3e-16 (c-BN) and 2e-15 (`yes` with CANDLE).
  - Known limits. **Passes with empty bands pick their basis at start-up**: when the read state's Hsub has an in-block
    off-diagonal > 1e-8, the 417b5410 block diagonalization (static and dynamic runs alike) rotates the orbitals, so two
    passes from one reference differ by a rotation of about (Hsub noise, 1e-16 to 4e-16 Ha) / (the set's leftover
    splitting). GBRV O2 and SO (pi pairs split 1e-7 Ha by the grid): ~1e-9, seen as 1e-11 to 1e-10 in dHstatic's and
    dOpert's off-diagonals; diagonals and set blocks unaffected. For an exactly degenerate set the passes' bases would
    differ and a contraction of 3N passes would get that set's splitting wrong. To pin one basis: one
    `perturb-static yes` pass with `State` in `dump End` writes the rotated orbitals; passes with that state as
    `initial-state` print no "Diagonalizing Hsub" line and agree to 8e-16 in the whole dHstatic (GBRV SO; crawfish
    `static_round_2026-12-24/lead_basis.py`). It holds on exactly degenerate sets (the orbital-Jacobian campaign's
    runs, reported 2026-12-24, office cluster, CH4 and TiCl4 with empty bands, GBRV and SG15): one random all-atom
    pass against the contracted 3N passes, all from the basis state, <= 1.9e-12 Ha/bohr in set eigenvalues (Td
    TiCl4's e and t2 included), no pass rotated, eps between passes <= 8.5e-14 Ha. On z-spin states
    the pass's -F.mode and forceNL differ from a normal run's by 8e-9 to 2e-7 Ha/bohr (the normal run's final Hsub
    rotation mixes occupied and empty orbitals): use the pass's own force blocks. An SCF's eigenvals file differs
    from the eigenvalues recomputed from its dumped orbitals when the run has empty bands (GBRV O2 2e-8 to 6e-8 Ha, CH4 2e-7,
    TiCl4 6e-7 to 1.2e-6). Cause (crawfish `static_round_2026-12-24/lead_eps_offset.py`, 2026-12-25): after the
    variational minimization `setEigenvectors` rotates over occupied and empty bands together and
    `converge-empty-states` band-minimizes every band in the fixed potential; neither updates the potential, so the
    file is the spectrum of the minimum's potential and the dumped orbitals carry the density one unmixed SCF step
    later (band structures in the two fixed potentials reproduce the two sets to 6e-12 Ha). The step overshoots:
    recomputed levels are -1.4 (CH4), -2.8 (O2), about -4 (TiCl4) times as far from re-converged levels as the
    file's. A restart at the minimizer's roundoff floor repeats it (TiCl4: another 3e-6 Ha), so never re-converge a
    ref that way. Effect on a static force: CH4 <= 1.5e-8 Ha/bohr, TiCl4 ~1e-7 (estimate). A pass uses its own eps
    (consistent with its own H): check eps between passes, not against the file.
    **Fixed on the local branch `analytic_dof_scfend`** (c84f29d9 = 9e08a840 + one commit, 2026-12-25; head ce215de4 since the hybrid repair below; worktree
    `~/Desktop/jdftx_hold/jdftx_analytic_dof_scfend`, Mac build `build_analytic_dof_scfend_claude`, `jdftx` only; never
    pushed, no bundle; merged into the local `analytic_dof` by fast-forward on 2026-12-26, once the crawfish
    orbital-Jacobian campaign had finished on 9e08a840 with 1f3e5a83 refs: user, 2026-12-26).
    `electronic/ElecMinimizer.cpp` `keepFilledSubspace`: with fixed
    fillings and the variational minimizer (not `electronic-scf`, not smearing, not hybrids),
    `ElecVars::setEigenvectors(true)` diagonalizes Hsub separately in each run of bands with equal fillings, and
    `convergeEmptyStates` puts the filled bands back after `bandMinimize`, keeps the top nEmpty eigenvectors of
    X^O X (X = the new bands projected off the filled ones; those eigenvalues are exactly 1) as the empty bands,
    then `elecEnergyAndGrad` + `setEigenvectors(true)`. Tested on the Mac (crawfish
    `static_round_2026-12-24/lead_scfend.py` / `.txt`): file against levels recomputed from the dumped orbitals
    1.6e-13 Ha on GBRV O2 / CH4 / TiCl4 (old 6e-8 to 6e-7), Si 2x2x2 4e-12 (np 2 1e-11), LinearPCM H2O 3e-9 (old
    1.5e-7); energies as the old build's to 6e-12 Ha; a same-input restart moves no level; a `perturb-static` pass
    by 9e08a840 from such a ref does no start-up rotation and its eps equal the file to 5e-11 Ha. Smearing,
    density mixing and no-empty-band runs agree with the old build to the scatter of two SCFs; PBE0 is
    bit-identical. The eigenvals file is now sorted within the filled and within the empty bands, not across
    them, and fixed fillings keep their orbitals: spin-restricted C2 (empty sigma_g below the filled pi pair)
    dumps force +0.01745 Ha/bohr against +0.01750 from the energies, where the old build dumped -0.43938 (the
    old global sort left the fillings on the wrong orbitals). Hybrids are excluded because the first version
    wrote levels 0.16 Ha off on H2 PBE0, so hybrid runs keep the offset. Cause (2026-12-25; crawfish
    `static_round_2026-12-24/lead_hybrid.py` / `.txt`): `bandMinimize` builds the ACE exchange operator
    (`prepareHamiltonian`) and marks it ready, and nothing clears `omegaACE` afterwards. With the mark set,
    `ExactExchange::operator()` takes the ACE branch, which adds exchange to HC only if HC[q] is allocated;
    `elecEnergyAndGrad` calls it with HC[q] empty, so Hsub gets no exchange (silently) and EXX is the ACE energy of
    the orbitals the ACE was built from. H2: filled level off by -EXX (0.16325 Ha) to 7.9e-8. With the mark cleared
    before the fix's final evaluation (test tree `jdftx_scfend_hybtest_claude`, env `JDFTX_SCFEND_HYB=2`, not
    committed) PBE0 passes: file vs recomputed levels 7.6e-13 Ha.
    **The stale mark is also a bug without the fix, in 9e08a840 and upstream 34880607**: a hybrid total-energy run
    with `converge-empty-states yes` computes no full exchange in any electronic solve after the first (H2 PBE0,
    second ionic step: Etot 2.04e-3 Ha off at the same geometry, gradient without exchange). **Repaired on
    `analytic_dof_scfend` = ce215de4** (2026-12-25, one commit on c84f29d9; local only; user: "Commit root fix"):
    `bandMinimize` calls `ExactExchange::clearACE()` when it built the ACE itself (`loopOuter`) and the run is not
    fixed-H, and `keepFilledSubspace` no longer excludes hybrids. H2 PBE0 with that build: file vs recomputed levels
    7.6e-13 Ha; two ionic steps with converge-empty-states follow the old build's run without it to 1.1e-9 Ha
    (smeared: 2.1e-8); `electronic-scf` = old build to 6.6e-9 Ha; PBE CH4 reproduces c84f29d9. Hybrids tested on H2
    only (no k-points, spin, range separation, np > 1, fluid). Every other branch and upstream still have the bug; not
    sent upstream. Equal fillings on non-adjacent bands are separate blocks. Not
    tested: z-spin with k-points, +U, GPU, geometry optimization, fractional fixed fillings.
  - Not tested: phonon, GPU, FD on any k-point / +U / fluid / smearing case, z-spin with a fluid, np > 1 with z-spin or
    smearing, the pinned basis at k-points or np > 1. Cost at 4 threads: a one-atom `yes` pass 21-24 s closed shell,
    34-36 s z-spin; peak 5.8-13 GB.
- Checked (Mac, 4 threads; final, 2026-12-17 23:06): the 15 priority molecules (N2, CO, P2, SiO, BF, NO+, CN-, NH3, PH3,
  NF3, CH2O; z-spin O2, S2, SO) on GBRV 20 Ha and SG15 40 Ha against the benchmark's ±0.01 Å central differences: 160 / 164
  levels within 0.005 eV/Å (median 0.0007), 164 / 164 sign classes at 0.05 eV/Å equal to FD and to PySCF CPKS. The 4
  misses are CO SG15 40 Ha (to 0.0125 eV/Å): the stored FD's step error on the grid-registry ripple (FD at ±0.005 bohr
  meets analytic to 0.0010, Richardson to 0.0003). dH Hermitian to 1e-12; mode = sum of single-atom runs to 1e-9; z-spin
  M = 0 equals no-spin to 5e-7; d8b44c2e vs 3da8a26e reruns <= 3.1e-7 Ha/bohr. Open shells: true residual 1e-6 to 2e-5
  although MINRES reports 1e-7 (levels still within 0.0022 eV/Å). Table: crawfish `analytic_dof/analytic_compare.csv`.
- **k-points and MPI (2026-12-18, Mac, team of lead + Fable advisor + two Opus coders + Opus tester; 417b5410).**
  Commits on top of d8b44c2e: f7826987 `Symmetries.cpp` (calcSymmetries ~444, checkSymmetries ~699): the
  perturbed-atom filter compared rot*pos + a with pos exactly; op.a is wrapped to [-0.5, 0.5), so true symmetries that
  map the atom onto a periodic image were dropped, and the kept set need not be a group (O2 along z at fractional
  (0.3, 0, z) in a cubic box died "do not seem to form a group"); now modulo lattice vectors with the file's own idiom.
  aaf7d02f: the fillings check (checkSupportedFeatures) and the aufbau check die on all processes (they looked at local
  states only: on np 2 the message was lost / the run hung). dfbfcbe2: `dHtau` passed `eVars.F[qnum.index()]`
  (QuantumNumber::index() is the SPIN index) to EnlAndGrad: every run on > 1 process at k-points died at the
  `operator*` assert; now the state's own F (an upstream bug, same lines in 34880607; 1-process numbers unaffected:
  F only enters the discarded energy). 417b5410: with z-spin + converge-empty-states the fixed-H band minimize after the
  SCF also moves the occupied orbitals, so the rebuilt Hsub has off-diagonals of gradient size (1.8e-6 tripped the
  1e-6 eigenvector die on an O2 crystal); Hsub is now diagonalized within the occupied and within the empty block
  (density unchanged) when the in-block off-diagonal exceeds 1e-8 (no-spin closed shells never fire it: stored runs
  bit-identical), the die looks at those blocks only, and the occupied-empty norm is printed on the "Empty bands" line.
  Input at k-points: as above plus `kpoint-folding`, optionally `kpoint` for a shifted mesh, `dump End ... Kpoints` (the
  table has no k or spin column). Automatic symmetries work for ONE perturb-ion line (group reduced to the ops fixing
  that atom and its direction, mesh reduced by them and by time reversal); a multi-atom mode needs `symmetries none`.
  A shifted mesh with symmetries on can print "WARNING: k-mesh symmetries are a subgroup" (fcc / hexagonal): results
  then differ from `symmetries none` by design. The FFT box depends on the symmetry list: pin `fftbox` when comparing
  symmetric and non-symmetric runs. Layout: nStates = nk x nSpins, q = ik + s*nk (s = 0 up = spin +1, s = 1 down; both
  spin blocks list the same k in the same order); `$VAR.kPts` one line per state `q [ k0 k1 k2 ] weight [spin +1|-1]`
  (k in reciprocal-lattice fractions, weights incl. the spin factor, sum 2); `$VAR.dEps` float64 [q][band];
  `$VAR.dHpert`/`dOpert` complex128, element (m,n) of state q at q*nB^2 + n*nB + m (numpy reshape(nS,nB,nB).swapaxes(1,2)).
  The reduced k list belongs to the mode (another atom or direction gives another list): match k across runs by
  coordinate (k or -k mod G, same spin), never by q. MPI: `mpirun -np N jdftx -c 1`; np > nStates works.
  Checked on 417b5410 (crawfish `analytic_dof/kpts.py`, tables `kpts_compare.csv`, `kpts_tests.csv`; calcs
  `~/calcs_local/research/crawfish/anl/dof_papers/analytic_dof/runs/kpts/campaign/417b5410/`): against own central FD
  (SCF 1e-12, h = 0.005 and 0.01 bohr, Richardson, levels followed in degenerate clusters), every level within
  0.005 eV/Å and every sign class equal: Si SG15 4x4x4 (3 directions + atom 1, automatic symmetries) max 5.2e-5 eV/Å;
  c-BN GBRV 20/80 shifted 4x4x4 two-atom mode 2.1e-4; buckled h-BN SG15 6x6x1 Slab 001 with / without embed, B along z
  4.7e-4 and in-plane 1.4e-4 / 2.4e-4 (in-plane: steps 0.00125/0.0025, see below); O2 crystal z-spin GBRV shifted
  2x2x2 1.27e-3 (FD points from LCAO: restarted from the reference state the z-spin minimizer stalls on the
  subspace-rotation path and fakes convergence). Noise-free: 3x1x1 supercell at Gamma vs primitive with
  `kpoint-folding 3 1 1` (Si 4.2e-8, c-BN 2.4e-8 Ha/bohr); symmetric vs full mesh 2e-8..3e-7 (z-spin 1.3e-5);
  np 2 / 4 vs 1 reading one state <= 1e-11 (Si), np 3 vs 1 z-spin 7.6e-11 dEps / 4.7e-10 dHpert, end to end 3e-8 /
  8e-7; mode = sum of single-atom runs 5e-12 (dHpert 1e-16); z-spin M = 0 = no-spin 2.6e-8; crystal moved by whole grid
  steps 8e-8; dEps(-k) = dEps(k) and dEps(Rk) = dEps(k) <= 7.6e-7. Gamma molecules unchanged (N2, O2, CO vs stored
  <= 3.2e-7 Ha/bohr); smoke: no new perturb-test failure, the R2 embed atom checks pass now. MINRES no-spin floor
  ~3e-8 true residual (ground-state gradient limit): never ask residualTol below 1e-7; z-spin residualTol 1e-9 diverges.
  Grid registry, new form: with B exactly on an FFT grid point, eps of the in-plane h-BN mode is sharp on a ~0.005 bohr
  scale (PBE reduced gradient at the B nucleus, whose valence pseudo-density has a hole): FD at 0.005/0.01 misses by up to
  0.011 eV/Å with non-h^2 step dependence, FD at 0.00125/0.0025 meets the analytic value; both atoms moved off the grid
  points, or LDA, give pure h^2 and 2.5e-5 / 2.6e-4 eV/Å at standard steps. The analytic value is the exact derivative of
  the discretized problem there.
- **DFT+U (2026-12-18, Mac, team of lead + Fable advisor + two Opus coders + Opus tester; 636303ea).** `perturb-ion`
  with `add-U` (NC and ultrasoft, no-spin and z-spin, Gamma and k-points, automatic symmetries for one atom, several MPI
  processes, U on the moved species, on another species, several shells and species). Commits on top of 417b5410
  (perturb/ only, every new line behind `eInfo.hasU`, so runs without add-U are bit-identical): 529170ca
  (`PerturbationInfo` members `dU_rhoAtom`, `dU_rhoAtomTau`, `U_rhoAtomDatom` sized with `rhoAtom_initZero`; refusal
  relaxed; `applyH` adds `rhoAtom_grad` with the ground-state `eVars.U_rhoAtom`; public
  `PerturbationSolver::getdU_rhoAtom(dU, dC)` = 0.5[U(rho(C+dC)) - U(rho(C-dC))] through `rhoAtom_calc` /
  `rhoAtom_computeU`: exact, since rho is quadratic in C and U_rho affine in rho, and it inherits rhoAtom_calc's MPI
  allReduce, Re part and symmetrizeSpherical; collective, never writes eVars.rhoAtom / U_rhoAtom), 26c65258 (response:
  `hessian` computes dU_rhoAtom from dC outside the q loop, the real `dHpsi` applies it with `rhoAtom_grad`),
  832245ac (explicit term of the moved atom J: in `calcdGradTau` d rho from D(C, dir) masked to J (static `keepAtom`,
  layout species > shell > spin > atom, a = j % nAtoms), plus the ultrasoft renormalization part from `dCatom`
  unmasked; in the real `dHtau` rhoAtom_grad with it and the commutator [H_U^J, D] C = H_U^J (D C) - D(H_U^J C), with
  dOpsi_J = -D Opsi_J); eigenvalueDerivs unchanged. Facts it rests on (read in the source): Opsi = setAtomicOrbitals(...,
  applyO = true) uses `OpsiRadial`, the atom's orbital with its OWN on-site augmentation only (SpeciesInfo.cpp setPsi), so
  a moved atom changes only its own columns and -D is the whole derivative (rhoAtom_forces' C^D(Opsi) is the whole
  explicit force); `rhoAtom_getV`'s derivDir is a k-derivative (r commutator), not d/dR; symmetrizeSpherical always takes
  the real part and, in a perturb-ion run, uses the reduced group and its atom map (initAtomMaps runs after the
  reduction), so masking after symmetrization is exact. perturb-test (B's commits 6d567278, ce495c45,
  99dc21bf, d1b84b0c, 636303ea):
  under add-U the test state is Cmin + 0.3 random (random states barely touch the atomic orbitals); new tests
  "U_rhoAtom", "U_rhoAtom w.r.t. atomic positions" (bound 1e-4: the forward-difference floor at h = 1e-7 is ~1e-5) and
  "gradient w.r.t. psi at symmetric-orthonormalized states" (setState(C2) instead of Cholesky Y2: a real Hessian
  test; without U it drops the old by-design 0.12 failure to 2e-7, but it prints only under add-U so no-U output keeps
  its test names); testGradientIsZero now sums over all states (crashed on MPI ranks without state 0). fe018b3b keeps
  refusing add-U for phonon (SpringConstant has no second derivative of E_U), incommensurate, and perturb-Vext / rhoExt /
  E-field alone or with perturb-ion: "Variational perturbation supports DFT+U only for commensurate perturb-ion."
  (checked: all four die; `perturb-minimize nIterations 0` skips every feature check, harmless: the solve then dies).
  Input: the recipes above plus `add-U <sp> <orb> <U-J in Ha> [<sp> <orb> <U-J> ...]` (several shells:
  `add-U Zn d 0.2 Zn 2s 0.1 S p 0.1`; `Vext <atom from 1> <V>` optional) and `dump End ... RhoAtom`
  ($VAR.rhoAtom: complex128 (2l+1)^2 matrices, species > shell > spin > atom).
  636303ea adds a Hessian-symmetry diagnostic after the last test (u.Av vs v.Au in the solver's dot at Cmin, and the
  XC kernel alone; printed without a "Testing" heading, so it is not in the pass / fail list) and returns after it when
  species 0 has one atom (testVPT read atpos[1]).
  Checked on fe018b3b (crawfish `analytic_dof/plusU.py`, tables `plusU_compare.csv`, `plusU_tests.csv`; calcs
  `~/calcs_local/research/crawfish/anl/dof_papers/analytic_dof/runs/plusU/campaign/plusU/`) against own central FD (SCF
  1e-12, h = 0.005 / 0.01 bohr, Richardson, clusters followed); levels within 0.005 eV/Å, largest deviation: Si SG15
  4x4x4 `Si p 0.2` along [111] with automatic symmetries 256 / 256, 2.4e-5; c-BN GBRV `N p 0.2` two-atom mode 256 / 256,
  1.5e-4, and B alone (U only on the other species) 256 / 256, 2.4e-5; c-BN SG15 B alone 256 / 256, 1.5e-3; O2 crystal
  z-spin 2x2x2 `O p 0.05` 128 / 128, 1.4e-3; CO GBRV `O p 0.2`, C or O moved, 5 / 5 each, 2.1e-3; TiCl4 `Ti d 0.15`
  20 / 22; ZnS 4x4x4 `Zn d 0.2 Zn 2s 0.1 S p 0.1` two-atom mode 738 / 832; ZrO2 4x4x4 `Zr d 0.15 O p 0.15`, O along x,
  756 / 768; MnH z-spin `Mn d 0.15` 13 / 22. Sign classes (0.05 eV/Å) equal on all 3574 levels. The misses: ZrO2's 12
  are crossover pairs split <= 4.3e-6 Ha, where FD at 0.005 / 0.01 is in neither limit (FD at 0.02 / 0.04 meets all 12
  within 3.4e-4); TiCl4's 2 are one pair split 3.3e-7 Ha (pairing the levels straight across the steps meets it,
  6.7e-5); ZnS's lie in Zn 3p clusters that the 1e-4 Ha grouping merges (cluster traces agree within 1.4e-3 eV/Å;
  regrouped at 1e-5 Ha 94 -> 16 misses; the no-U twin misses 36, traces within 8.9e-5); MnH's are Mn 3p pairs and one
  minority pair (straight pairing meets them) plus a one-signed 0.003-0.0056 offset on nondegenerate levels, which is
  the solve floor (true residual 3.2e-6, Limits; the no-U twin misses 5). MnH needs its atoms off the FFT grid points
  (generic offset (+0.031, +0.047, +0.040) bohr): on them PBE gives eps(u) a |u| kink, the analytic value is a one-sided
  slope and central FD misses (21 / 22 levels, without U too; LDA or the offset removes it; a half-grid offset died in
  ZPOTRF). U contribution dEps(U) - dEps(0), median / max eV/Å: Si 0.53 / 3.0, c-BN 0.074 / 0.42, O2 crystal
  0.24 / 0.67, CO 0.86 / 1.6, ZnS 0.020 / 0.54, TiCl4 0.052 / 0.25, MnH 0.15 / 1.19, ZrO2 0.044 / 1.10 (Zr moved:
  <= 1.4e-3, blind by inversion). Noise-free: `add-U Si p 0` vs no add-U line 0.0; np 2 / 4 vs 1 (Si) <= 1.2e-11
  Ha/bohr, np 2 vs 1 (CO) 1.4e-11, np 3 vs 1 (O2 crystal) 4.6e-11 dEps / 5.0e-10 dHpert (relative); 3x1x1 supercell vs
  `kpoint-folding 3 1 1` 5.8e-8; mode = sum of single-atom runs 5e-12; automatic symmetries (6 ops kept) vs none (Si)
  2.7e-8; dHpert Hermitian to 1.2e-15; rigid translation with U exceeds the no-U ripple by <= 2.8e-4 eV/Å (Si, c-BN,
  CO, and `Vext 1 0.05` on c-BN SG15). perturb-test with U: U_rhoAtom 1e-6..9e-6, w.r.t. positions 1e-7..2e-6,
  symmetric dgradpsi 1.4e-7..5.2e-7, Hamiltonian and gradient w.r.t. positions 1e-7..3e-7. Kept failing: ZrO2
  automatic symmetries vs none 1.4e-6..2.1e-6 Ha/bohr (without U too: an upstream SCF gap, Upstream bugs); O2 crystal
  run-to-run dHpert 1.56e-9 relative (tolerance 1e-9). Without add-U: the k-point cases bit-identical to 417b5410, N2 /
  O2 / CO vs stored <= 1.2e-7 Ha/bohr. 636303ea vs fe018b3b, one stored state each, -c 1: Si bit-identical, CO 1.4e-11,
  O2 crystal 1.9e-10 Ha/bohr (same-build run-to-run 5.4e-10). Hessian symmetry (636303ea diagnostic): no-spin N2
  1.3e-14 with U, Si 7e-15; z-spin O2 SG15 2.5e-3 with U, 2.6e-4 without, MnH 1.6e-5 / 4.6e-6. The z-spin asymmetry is
  the finite-difference XC kernel's (`ExCorr::get_dVxc`; the ratio equals the grid volume element with and without U),
  not U's; it set the MINRES floor of open shells until f46acb10 (next bullet).
- **Implicit solvent and the spin XC kernel (2026-12-19, Mac, team of lead + Fable advisor + two Opus coders + Opus
  tester; 06ba7000).** `perturb-ion` with `fluid LinearPCM` (pcm-variant GLSSA13, the default, or CANDLE), with or
  without ionic screening (`fluid-cation` / `fluid-anion`), neutral and charged solutes, NC and ultrasoft, Gamma and
  k-points (Slab + embed), several MPI processes, with add-U and with z-spin. Commits on top of 636303ea:
  Task 0 (spin XC kernel; `analytic_dof_fluid_b`): f46acb10 `ExCorr::getSecondDerivativesSpin`, an exact per-point
  5x5 two-spin kernel in (n_up, n_dn, sigma_uu, sigma_ud, sigma_dd) from central differences of the analytic first
  derivatives (steps: n_s 1e-7 relative; sigma_ss eps (sigma_ss + 60.77 n_s^(8/3)); sigma_ud (eps/2)(sigma_uu +
  sigma_dd + floors); the lower stencil capped so every sigma stays >= 0 and densities at 0; rows masked below n_s
  5e-10 (density) / n_tot 1e-9 (sigma)), cached by updateExcorrCache, used by get_dVxc for nCount 2; spin no longer
  forces the global-step finite-difference kernel (libXC + spin and meta-GGA still do). 0e1b6580: perturb-test kernel
  check per channel. Fluid (`analytic_dof_fluid_a`, merged as 69c9e369 and 06ba7000): 60941c85, 781b68ec, 5e0cbf8c,
  1a9b087a, 28fa7656, 5cd453d5, 4bd68c85. `PerturbationSolver::getdVfluid(drho, dnCavity, m)` (~1142) is a central
  difference of the fluid potential d_fluid + V_cavity through the fluid's own interface (set, solve,
  get_Adiel_and_grad) with the inputs built as ElecVars::EdensityAndVscloc builds them (nCavity = n + nCore +
  nChargeball, rho = n + rhoIon + rhoExternal): response in getdVsclocPsi (dn into both rho and nCavity, step
  1e-7 |n| / |dn|), explicit term in getdVsclocTau (-D of the moved atom's ion-width-smoothed rhoIon and of nCore, with
  the atom itself moved by a fixed 1e-4 bohr in atpos during set, which CANDLE's full core and dispersion read). Each
  ± solve is `solveBest` (~1111): LinearSolvable::solve's PCG operation for operation on the fluid-grid right-hand
  side (one `friend class PerturbationSolver;` in fluid/PCM.h), threshold 1e-15 of the reference charge's residual
  measure, returning the lowest-residual iterate and stopping 60 iterations after the last new best; the reference is
  polished once per call and the -h solve starts at 2 phi0 - phi(+h); the reference state is restored (polished)
  afterwards. Every new line sits behind `eVars.fluidSolver`: runs without a fluid are unchanged. The run prints
  `getdVfluid: n of m fluid solves stopped at their best iterate, max best/r0 of the stalled solves = X` after the
  true residual, and a WARNING when X > 1e-4.
  Input: the recipes above plus the fluid lines (`fluid LinearPCM`, `fluid-solvent H2O`, optionally `pcm-variant
  CANDLE`, `fluid-cation Na+ 0.1`, `fluid-anion F- 0.1`) and `fluid-minimize knormThreshold 1e-15` in the SCF AND in
  every run that reads its state (production's 1e-13 moves levels by up to 5.5e-7 Ha; a one-time WARNING fires above
  3e-8 of the reference measure). `fluid-initial-state` is optional (3e-11 Ha/bohr). With Isolated or Slab truncation
  keep `coulomb-truncation-embed` (JDFTx then runs the fluid with a periodic kernel on the doubled box).
  Checked on 06ba7000 (crawfish `analytic_dof/fluid.py`, tables `fluid_compare.csv`, `fluid_tests.csv`; calcs
  `~/calcs_local/research/crawfish/anl/dof_papers/analytic_dof/runs/fluid/`) against own central FD from the 636303ea
  calibration (SCF 1e-12 with fluid-minimize 1e-15, h 0.005 / 0.01 bohr, Richardson; clusters under 1e-4 Ha by sum):
  345 / 347 levels within 0.005 eV/Å, every sign class (0.05 eV/Å) equal. H2O GBRV 16 bohr cube, one O-H bond moved,
  GLSSA13: Periodic 4 / 4 max 1.6e-4 eV/Å, null fluid (epsilon 1, no cavity tension) 4.4e-5, Isolated + embed 1.9e-4;
  CANDLE 3.8e-5; CANDLE + 0.1 M Na+ / F- 3.4e-4; OH- (CANDLE + ions) 2.1e-3; SG15 40 Ha H2O 1.2e-4, OH- 4.6e-4; buckled
  h-BN SG15 6x6x1 Slab + embed, B along z: GLSSA13 144 / 144 2.1e-4, CANDLE + ions 144 / 144 5.3e-4 (its FD's uniform
  part is uncertain by +-8e-4: Richardson at 0.0025 / 0.005 vs 0.005 / 0.01); CO + `O p 0.2`, CANDLE + ions 5 / 5 3.9e-3
  (a pi pair; straight pairing 3e-4); O2 z-spin CANDLE 12 / 14 (minority pi / pi* pairs split < 1e-4 Ha; straight
  pairing <= 4e-4, sums <= 6.7e-4; the no-fluid twin misses the same); production NO2+ in its 37.8 bohr box, CANDLE +
  ions, 8 / 8 2.0e-4 (3127 s, 17.2 GB; SCF 14.6 GB; FD pair 1423 s). Fluid contribution FD(fluid) - FD(no fluid), max
  per case 0.15-1.5 eV/Å. True residuals 5.5e-8..1.1e-7 in 17-25 MINRES iterations. Noise-free: null fluid = no-fluid
  twin to 5e-11 Ha/bohr; without fluid-initial-state 8e-11; dHpert Hermitian <= 3.5e-14; refusals 11 / 11. Kept
  failing: mode = sum of single-atom runs 7.0e-9 (twin 3.1e-9, kpts' TIGHT solve 2e-11: solve-limited); np 2 vs 1 on
  h-BN GLSSA13 1.1e-9 against 1e-9 (eigenvalues 5e-15). Without a fluid: dEps of S1 / S2 / U1 equal 636303ea's to the
  printed digits (eigenvalues 1.1e-10 Ha apart: SCF run to run); N2 / CO vs d8b44c2e <= 5.6e-8 (69c9e369); R1 O2 moves
  1.67e-4 Ha/bohr on the top empty diffuse band of each spin only (eps -0.0081 / -0.0047 Ha, ~4 %; the spin-kernel change;
  its true residual 1.73e-6 -> 6.25e-8; occupied levels vs FD 9 / 9). Spin kernel: Hessian-symmetry diagnostic z-spin O2
  PBE 7.1e-3 -> 6.4e-10 (shifted 1.1e-9, LDA 1.05e-9), MnH `Mn d 0` 3.6e-5 -> 8.4e-9; MnH no-U true residual 9.5e-5 ->
  5.0e-8; np 1 / 2 / 4 <= 4.5e-11; earlier z-spin cases pass (U3s and S4 128 / 128, R1 / R2 O2 9 / 9). MnH no-U vs FD
  (h 0.0025-0.04): 17 / 22, 21 / 22 with near-degenerate pairs by sum, cluster sums within (max 1.6e-3); the miss is
  q1 b10, the empty minority level (-0.018 eV/Å; cause not established: a spin cap of 1e-12 moves it by only 2.3e-3,
  2026-12-22). MnH's D(h) is not smooth for
  h >= 0.01 bohr (occupied levels drop ~0.01 eV/Å between 0.0025 and 0.01): use Richardson(0.0025, 0.005) there (meets
  the analytic value within 7e-4). With U: 12 / 22 (17 with straight pairing). Cost, analytic run / FD pair at h 0.005
  with the reference state on disk: 0.75-0.94 periodic / slab, 1.7-2.2 embedded neutral molecules, 3.6-4.5 embedded
  anions (8-107 s per MINRES iteration).
  Fluid limits: with ions on an even FFT grid the inner solves stall (Upstream bugs) and stop at their best iterate
  (best/r0 up to 3e-5 in the campaign; the h-BN CANDLE + ions solve reaches a true residual of 1.0e-7, not better); odd
  grids converge (21x21x105: 224-266 CG iterations). The polished reference phi is left in the fluid, so fluidState /
  RhoDiel dumped at End come from it (no number affected). The fluid SCF reproduces levels only to ~1e-8 Ha run to run
  (636303ea against itself), so FD references need h >= 0.005 bohr. solveBest prints no "Initial:" / "Will stop at"
  lines; inner CG counts are logged only in verbose mode.
- **Smearing and fixed potential (2026-12-22, Mac, team of lead + Fable advisor + two Opus coders + Opus tester;
  8d4c26b5).** `perturb-ion` with `elec-smearing` (Fermi, Gauss, Cold, MP1) at fixed N and at fixed potential
  (`target-mu`, smearing only), with k-points, z-spin (free M; constrained M at fixed N), add-U, LinearPCM GLSSA13 /
  CANDLE with or without ions, several MPI processes. Commits on top of 06ba7000 (perturb/ only; every new line behind
  `fillingsUpdate == FillingsHsub` except 8d4c26b5's cap): e3c2be5e (`analytic_dof_smear_b`: 2db54844 `target-mu`
  allowed with smearing, refused with constrained magnetization; perturb-test smearing checks T1-T3 in
  TestPerturbation.cpp), merge c9fb956e of `analytic_dof_smear_a` (fa155f99 plumbing: `PerturbationGradient::Z`, dot
  without the factor 2 of X, `fillingsInit`, `applyFop`, `dmuOf`, a fillings argument on `getdn` / `getdU_rhoAtom`;
  926f4662 the operator; 0dfd7d3d; 77c49224 the X column scaling; bf4aebd4 the Nyquist projection below), ffd91f14
  (9e652e5b's chargeball die again: the merge had lost it), 889b4e7f (the kernel's input density lifted to nCut/2
  below nCut: an LDA NaN on no-spin LDA + ultrasoft, present since d8b44c2e; no finite result changes), 8d4c26b5
  (no-spin XC-kernel density cap nCut 1e-9 -> 1e-12, PerturbationSolver.cpp ~854; the spin cap stays 1e-9).
  Design: one symmetric operator for MINRES mirroring the aux-Hamiltonian (Haux) minimizer, no outer loop. Unknowns X
  (wavefunction change, O-orthogonal to all computed bands) and Z (first-order Haux); Fop(Z) =
  dagger_symmetrize(smearGrad(muEff, Haux eigs, Z - dmu 1)) (JDFTx's divided differences, f' on the diagonal); dmu =
  sum w tr(f' Z) / sum w tr(f') per group at fixed N (one group; per spin with constrained M), 0 at fixed mu. Av.X =
  w {P^[dH C + H dC - O dC Hsub] F + R_eff Fop(Z)}, Av.Z = w Fop(dHsub_eff - Z), with R_eff the residual of the bands
  with |f| < 1e-8 only (their X columns dropped: the filled bands' residual makes a saddle that kills the
  occupied-empty response). Driving terms: -0.5 dOsub over all bands, projection on all bands, b.Z = w Fop(dHsubatom).
  Preconditioner: kinetic on X, then |f|^-1/2 per column, |Fdd|^-1/2 on Z. The reference is used exactly as read
  (`wavefunction read` + `elec-initial-eigenvals`, which sets Haux; the run dies without the eigenvalues; no aufbau
  check, no rotation). bf4aebd4: with ionic screening AND smearing or `target-mu`, solveBest projects the fluid
  operator's output and the preconditioned residual off the Nyquist planes of an even fluid grid (the state's Nyquist
  part stays at phi0's); off otherwise, and the `shortcut:` comment at ~1381 is about this projection only.
  Input. Reference by density mixing: the usual lines plus `elec-smearing Fermi 0.01` (any kind), `elec-n-bands` well
  above N/2 (top band's f below 1e-8), `converge-empty-states yes`, `electronic-scf nIterations 300 energyDiffThreshold 0
  residualThreshold 1e-10 eigDiffThreshold 1e-13`, `dump End State BandEigs Kpoints Fillings`; with a fluid
  `fluid-minimize knormThreshold 1e-15`; fixed potential adds `target-mu <mu in Ha>`. Analytic run: the same lines with
  `electronic-minimize energyDiffThreshold 1e-12 nIterations 1000` for the SCF line, `perturb-minimize nIterations 300
  algorithm MINRES residualTol 1e-7 residualDiffThreshold 1e-8`, the `perturb-ion` lines, `dump End BandEigs Kpoints
  Fillings`, `wavefunction read <ref>.wfns`, `elec-initial-eigenvals <ref>.eigenvals`, with a fluid
  `fluid-initial-state <ref>.fluidState`, at fixed mu also `elec-initial-fillings read <ref>.fillings` (else the
  fixed-mu start shifts Haux to the input's neutral count). Output after the unchanged dEps table: `Smearing: mu, Bz,
  max ||Fop(Hsub - Haux)||, max top-band f, ||grad*act(1-F)|| / ||HC*act(1-F)||` (WARNINGs above 1e-6, 1e-8, 1e-6),
  `dFill q band f fP df` lines (f, f', df times spinWeight; df = f' (dEps - dmu)), `Fillings response: dmu dBz dN
  dN(density)` (dN = 0 at fixed N; dN(density) is the integral of the first-order density), dump `$VAR.dFillings` (per
  band, paired with the block dEps: inside a degenerate shell compare shell sums).
  Checked on 8d4c26b5 (crawfish `analytic_dof/smear.py`, tables `smear_compare.csv`, `smear_tests.csv`, notebook
  section 9; calcs on the Ext4TB drive, `.../calcs_local/research/crawfish/anl/dof_papers/analytic_dof/runs/smear/`)
  against the team's own Richardson FD (h 0.005 / 0.01 bohr, 0.0025 where those disagree; references by density-mixing
  SCF on 06ba7000): every cluster with f > 1e-3 within 0.005 eV/Å on all 18 cases (6346 / 6346, max 1.8e-3); every
  cluster sum with f > 1e-9 within on Al4 4x4x4 GBRV with Fermi / Gauss / Cold / MP1 (D1 361 / 361, max 5.6e-7), Al4
  SG15 (490 / 490), bcc Fe2 z-spin with free M, +U and constrained M (1489-1490 each, max 3.1e-5), tetrahedral Pt4
  (restricted, Fermi 0.001 Ha, 48 bands; bond and scale modes 14 / 14; against the DOF benchmark's ±0.01 Å pairs 9 / 9
  sets, max 1.3e-3), CO (Fermi 0.01; in CANDLE + ions at fixed N and at fixed mu mid-gap), an Al(111)-O slab in CANDLE
  + ions at fixed N (317 / 317, max 4.6e-3) and the production-like Cu(111) 2x2 + O slab (GBRV, k 2x2x1, Slab + embed,
  CANDLE + ions, fixed mu; 177 / 177, max 4.8e-3). dmu against the FD of mu (Ha/bohr): Al4 6.500962e-6 / 6.5e-6, CO
  −0.1182254 / −0.1182274, Pt4 −1.222504e-2 / −1.222048e-2 and −3.666339e-2 / −3.665352e-2, Al-O slab −1.423777e-2 /
  −1.423465e-2; constrained M per spin 2.852327e-5 / 2.853953e-5 and 6.947687e-6 / 6.971585e-6. dN at fixed mu against
  the FD of N (e/bohr): CO 1.986081e-4 / 1.985950e-4, Al-O slab 0.2192332 / 0.2192361 (even grid) and 0.2191580 /
  0.2192564 (odd), Cu slab 0.4407933 / 0.4406141. Fixed-mu identity dEps_mu − dEps_N = −(deps/dmu) dmu_N within 0.04 %
  of the effect on the odd-grid slab. Noise-free: width -> 0 = fixed fillings (CO, 6.4e-6 Ha/bohr); mode = sum 9e-12;
  MPI np 2 / 4 = np 1 to 1e-9 where the solves stop at the same iteration (Al4, Fe2); dH / dO Hermitian <= 9e-14;
  perturb-test T1 <= 6e-14, T2 on the periodic metal X 1.2e-9 / Z 4.0e-8, T3 <= 8e-8. Without smearing: S1_111,
  S2_mode, U1 bit-identical to 06ba7000; a no-spin fluid H2O (F1) moves 4.6e-8 Ha/bohr toward FD and a no-spin
  molecule's top empty diffuse level 2.0e-5 Ha/bohr away from FD (1.0e-3 eV/Å): the 8d4c26b5 cap also applies to fixed
  fillings. Cost (Mac, 4 threads, under another job's load): analytic run / FD pair from the stored state 0.25 (Cu slab,
  299 s against 1215 s) to 0.79 (Al-O slab); memory 1.4x (Pt4, 9.6 GB) to 2.5x (slabs) the SCF's. On a GPU: the
  "Perlmutter GPU round" bullet below. Production recipe: a density-mixing SCF reference as above (Haux residual ~1e-10, top band empty), then one
  analytic run per mode reading it; trust levels in the density (f > ~1e-6) and cluster sums; check the printed true
  residual and the Smearing line's WARNINGs.
- Limits: fractional fillings only through `elec-smearing` with commensurate `perturb-ion` (fixed fractional fillings
  without smearing are refused, including uniform fractional scalar fillings that upstream accepted: a regression;
  phonon, incommensurate, Vext / rhoExt / E-field with smearing are refused); `target-mu` only with smearing, refused
  with constrained magnetization; `algorithm CG` with smearing not covered (MP1 / Cold make the operator indefinite: use
  MINRES); commensurate (q = 0) only for spin; no noncollinear, EXX,
  meta-GGA; +U with commensurate perturb-ion only (above); fluids only as LinearPCM with pcm-variant GLSSA13 or CANDLE
  and commensurate perturb-ion (NonlinearPCM, SaLSA, classical-DFT fluids, the other LinearPCM variants and fluids with
  phonon / incommensurate / Vext / rhoExt / E-field die; with fixed fillings `target-mu` dies on the fillings check); z-spin uses the exact
  two-spin XC kernel since f46acb10 (libXC + spin and meta-GGA still use the finite-difference kernel, which makes the
  Hessian asymmetric and floors MINRES): use residualTol 1e-7 and watch the true residual; empty-band dEps valid only if the empty bands are converged (d8b44c2e
  prints "Empty bands: ||grad*(1-F)|| / ||HC*(1-F)||" and warns above 1e-5; N2 in a 10 Å box with `converge-empty-states
  yes` still showed 1e-4). Isolated + embed: upstream's explicit local term `-D(Vlocps)` had a face term (D on the
  periodic repeat of the embedded long-range potential) that biased near-vacuum levels (N2 diffuse empty band 33 %); fixed in
  d8b44c2e by differentiating the point charge before the Coulomb operator in `getdVsclocTau` (bound levels move <= 2e-9
  Ha/bohr, Periodic unchanged, perturb-test atom lines under embed 2e-2 -> 2e-7; the N2 diffuse band then sits 1-3 % from
  FD, likely its own empty-band convergence). `SpringConstant::dsqEloc` has the same non-commutation, not fixed (comment).
  Degenerate sets are grouped by a fixed 1e-4 Ha (PerturbationSolver.cpp ~316, `shortcut:` comment): clusters split
  1e-5..1e-4 Ha (ZnS Zn 3p) come out as block eigenvalues of the whole set (compare cluster traces there), and pairs
  split ~1e-7..5e-6 Ha are not grouped and need FD at large steps (0.02 / 0.04 bohr) or straight pairing. No-spin with
  empty bands at k-points: the SCF creeps to the iteration cap (ZrO2, with and without U), so give no-spin runs
  occupied bands only. With PBE keep atoms off FFT grid points (+U bullet: the |u| kink).
  Smearing (2026-12-22): diffuse levels far above mu (13+ widths, f < ~3e-6) on slabs, and Pt4's empty clusters, miss FD
  by up to 0.05 eV/Å, with size and sign depending on the FFT grid. The 2026-12-23 debug round (bullet below) measured
  the cause on Sgp, Sg and MnH, and 0.88 of the miss on Pt4 (inferred on the other slabs): d eps/dR is defined there
  only to about the miss. Use levels in the density. The XC
  kernel density cap is 1e-12 without spin and 1e-9 with z-spin (and in the finite-difference kernel mask, ExCorr.cpp
  ~1175, reached only by z-spin meta-GGA or libXC), so a closed shell run as z-spin does not reproduce its no-spin run on
  diffuse empty levels (Al-O slab without fluid: 35 against 12 misses of 309). Per-level values inside exactly
  degenerate sets need the reference's Haux residual below ~1e-8 (a minimizer state from LCAO reaches ~3e-6: compare
  cluster sums), and the Hsub off-diagonal guard (1e-6) refuses many from-LCAO references: give a density-mixing SCF
  reference. Top-of-window empty bands are not valid (the run warns). MPI and thread count on a fluid slab (Sc: CANDLE + ions, fixed
  mu) at residualTol 1e-10, 58 iterations each (2026-12-22): np 2 vs np 1 6.7e-8 Ha/bohr, -c 4 vs -c 1 alone 6.6e-8, so
  not MPI; the printed true residual floors at 4.5-7e-8 there while dEps keeps converging. The earlier np 2 vs 1 4.8e-7
  is residualTol 1e-7's convergence error (each 1e-7 solve 4.5-5.6e-7 from the 1e-10 ones). Claim no MPI or thread
  independence better than ~1e-7 Ha/bohr on fluid cases; a z-spin fluid solve's floor is ~6e-8 Ha/bohr. A z-spin run from LCAO is not bit-reproducible, even at -c 1 (9.3e-7 Ha/bohr), while
  two builds reading one state agree to 3e-11. perturb-test T2 fails on molecules (X floor 2e-5..2.4e-4 from the vacuum;
  CO with Periodic Coulomb keeps 5.3e-5). Verified with smearing from density-mixing references (Al4, 2026-12-22): supercell = k-mesh
  4.6e-9 Ha/bohr; nBands 5.2e-7 on kept levels (2.5e-8 in the density; the top cluster of each k is not independent,
  2.5e-5). Symmetry reduction: a perturb-ion run keeps only the operations that leave the displacement invariant, so it
  cannot read a full-group reference (other k set: "Length of eigenvals was 1600 instead of 2080"); make the reference
  with `symmetries manual` and the reader's `symmetry-matrix` lines (a `jdftx -n` dry run with `debug Symmetries` prints
  them) or with `symmetries none`. With the atoms on FFT grid points and the band window ending on a complete degenerate
  cluster it passes on every kept level (7.0e-7; exact parity sums <= 5.2e-8). At a generic geometry the symmetrized
  problem differs from the unsymmetrized one, whatever the band window and solve tolerance (24 bands, solves at 1e-10:
  occupied levels 1.1e-6 Ha/bohr, all kept levels 3.5e-6, dmu 1.8 %): the two reference SCFs already differ in their
  levels by 2.9e-7 Ha, against 2.8e-8 with the atoms on grid points. The unsymmetrized SCF breaks the symmetry on an
  even dense grid (z singled out) and with the atoms off the grid. Fractional translations that are not grid vectors
  are not the whole cause: the 36^3 diagonal cell has none and still differs by 5e-7 Ha/bohr. On f > 1e-9 levels each
  side is the derivative of its own SCF
  (debug round, bullet below). Compare reduced and unreduced
  runs only to ~1e-6. A window that cuts a degenerate cluster leaves the empty cluster next to it with opposite-parity
  admixture from outside the window (8-fold cluster at mu + 0.42 Ha: 4.3e-6 at 20 bands, within at 24): end the band
  window on a complete cluster.
- **Debug round (2026-12-23, Mac, team of lead + Fable advisor + two Opus coders + Opus tester; crawfish
  `analytic_dof/HANDOFF_smearing.md`, top section; reviews in `analytic_dof/debug/advisor/`).**
  - **The diagnostic (63dfb7f5, merged).** It is off unless `JDFTX_DELTA_N` is set: a comma list of t, or a non-number
    for 1e-7,1e-6,1e-5,1e-4,1e-3,2.5e-3,5e-3. With it unset the output is byte-identical.
    - Per level and t it prints <psi_n|(Vxc[nXC + t dd] - Vxc[nXC - t dd]) / 2t - K dd|psi_n>, with
      dd = dn + dnatom + getdnXC(dnCore). That is the part of an FD at step ~t that the linear kernel K does not
      give.
    - It is binned by nXC = n + nCore/nSpins: n_s <= 0 (split by whether the other channel is above the cap), under
      the old caps, then decades.
    - What predicts a cap change depends on the system. On Sgp and MnH the under-cap bin gives the move. On Pt4 the
      move is 0.643 × the small-t total, an empirical factor.
  - **Diffuse levels (cause measured on Sgp, Sg and MnH; Pt4 0.88 of the miss attributed).** Advisor's statement:
    "For a level with weight where the XC density n + nCore rings through zero (vacuum-side empty levels of the slabs
    and Pt4, MnH's empty minority levels), eps(R) of the functional as JDFTx evaluates it (density capped at zero) is
    continuous but gains a cube-root onset each time a grid point crosses zero, once per ~1e-5 bohr of the atom's path
    on Sgp and ~2e-6 on MnH; the analytic dEps is the slope at R between two onsets, a finite difference over 1e-3 to
    1e-2 bohr is the mean slope across hundreds of onsets, and the two differ by 0.002 to 0.03 eV/A on these levels
    with neither in error, so d eps/dR is defined there only to about that."
    - Levels with f > 1e-3 stay within 0.005 eV/Å (6346 / 6346).
    - The 0.002-0.03 range covers the cases examined; Smo's stored misses reach 0.05.
    - Sgp: the miss is all XC (FD(V) − DVscloc reproduces it to ≤ 1.1 %), and delta_n(h)/miss is 0.93-0.97.
    - Smo has Sg's signature (analytic < FD). Sm, Sc and Pc (even grids) miss with the other sign or mixed. These
      four were not run with the diagnostic.
  - **MnH's empty minority level q1 b10 (−0.018 eV/Å): the same mechanism.** The terms below are at different t, not
    parts of one sum.
    - At t = 2.5e-3 the capped-row bin carries +0.0130 of a +0.0138 eV/Å total (FD − analytic at that step +0.0166).
    - At small t, the spin kernel's cap (1e-9 against the SCF's 1e-16) adds +0.0020.
    - At small t, a cross term dV_s/dn_s' that the symmetric kernel lacks adds +0.0005. It is not implemented:
      MINRES needs a symmetric Jacobian.
    - No FD step referees q1 b10-b12.
  - **Symmetry at a generic geometry: documented.**
    - dEps with symmetries meets its own SCF's FD to 4e-9 Ha/bohr.
    - The unreduced dEps meets the unreduced FD to 1.5e-8 on f > 1e-9 sets (fftbox 37, generic). On empty clusters
      the two differ by up to 4.1e-6.
    - The gap between the reduced and unreduced runs is the unsymmetrized SCF's own symmetry breaking: up to 8e-7
      Ha/bohr on occupied levels and 4.8e-6 on empty ones.
    - Splittings inside degenerate sets on the reduced side have no FD referee. One empty level (q7 b22) is open.
  - **Kernel caps = `nCutoff` (5fcfb01b) is NOT merged.**
    - The campaign rerun keeps f > 1e-3 within 0.005 eV/Å (6346 / 6346).
    - Pt4's breathing-mode empty clusters go from −0.0129 / −0.0174 to +0.0127 / +0.0124 eV/Å.
    - Pc q3 b89 and D0's width -> 0 go from pass to fail; P4s b43 and b44 go from fail to pass.
    - Neither tested cap (1e-12, 1e-16) passes Pt4. A spin cap of 1e-12 (the no-spin value) is an option that has
      had no campaign.
- **Perlmutter GPU round (2026-12-23, team of lead + Fable advisor + two Opus coders + Opus tester; crawfish
  `analytic_dof/gpu_round_2026-12-23/`, notebook section 10).**
  - **Builds of record:** `~/jdftx_compile_test/ben/build-gpu-analytic-dof-1f3e5a83` (default: CUDA 13.2, cray-mpich
    9.1.0) and `build-gpu-managed-analytic-dof-1f3e5a83` (managed: CUDA 12.9, cray-mpich 9.0.1).
    - Source `jdftx-git-1f3e5a83`, sent by git bundle; no remote is involved.
    - Script `build-analytic-dof-1f3e5a83.sh default|managed`, a copy of `build-3a385532.sh`. It writes `run_env.sh` and
      `BUILD_INFO`.
    - The 63dfb7f5 builds stay beside them.
    - They are not in `~/jdftx_prod` channels and are not promoted, so perlStuff's `get_exe_cmd` never picks them.
    - Launch with the build's own `run_env.sh` and `srun <build>/jdftx_gpu`. The `jdftx` in the same dir is the CPU
      binary.
  - **Job script** (the tester's `gpu.py job` writes this):
    - WorkDir and every file on /pscratch, never in home.
    - Submit with `cd <scratch calc dir> && sbatch job.sh` or `sbatch -D <scratch dir> job.sh`.
    - Then `sacct -j <id> -X -n -P -o JobID,WorkDir` must show /pscratch.
```bash
#!/bin/bash
#SBATCH -J adof
#SBATCH -A m4025
#SBATCH -q debug                 # or regular_ss11 for long runs
#SBATCH -C gpu                   # gpu&hbm40g only with the managed build, for systems whose default-build peak passes 40 GB
#SBATCH -N 1
#SBATCH -t 00:30:00
#SBATCH --ntasks-per-node=4
#SBATCH -c 32
#SBATCH --gpus-per-task=1
#SBATCH --gpu-bind=none
case "$PWD" in /pscratch/*) ;; *) echo "WorkDir $PWD is not on /pscratch" >&2; exit 1 ;; esac
BUILD=$HOME/jdftx_compile_test/ben/build-gpu-analytic-dof-1f3e5a83
. $BUILD/run_env.sh
export JDFTX_GPU_SYNC_MPI=1      # required by design (gpuSyncMPI defaults off, core/GpuUtil.cpp:38); not tested without it
export MPICH_GPU_SUPPORT_ENABLED=1
export SLURM_CPU_BIND="cores"
export JDFTX_CACHE_SIZE=40000    # MB per process, as production psubmit.sh
unset JDFTX_DELTA_N JDFTX_MEMPOOL_SIZE   # delta_n is a print-only diagnostic; keep the default memory pool
srun -n 4 -c 32 --gpus-per-task=1 --gpu-bind=none $BUILD/jdftx_gpu -c 32 -i in -o out   # no -d: every rank opens the out "w", a late one truncates the banner
```
  - **Check in the out:**
    - the banner `git hash 1f3e5a83`;
    - `gpuInit: Found compatible cuda device`;
    - `gpuInit: sync before MPI is on`;
    - `Run totals: 4 processes, 128 threads, 4 GPUs` (np 4);
    - then the `dEps` block.
  - **GPU facts:**
    - `gpuSyncMPI` is false by default here and in every production commit. ccde9bdc, the fork commit that turns it on
      by default, is on none of them.
    - `JDFTX_GPU_SYNC_MPI` set to any value, even 0, turns it on. A bare srun lacks it.
    - The delta_n diagnostic read freed host memory on the default flavor: `rho[s]->data()` was taken before
      `integral()`'s `dataPref()` moved the data to the GPU. Its closure was 1.6e+2, against ~1e-16 on the Mac. It is
      fixed in 1f3e5a83, and dEps was never affected.
    - `perturb-test` / FD tests segfault on the GPU (upstream `sampleField`), so run them on CPU.
    - Fluids with ions plus smearing or `target-mu` take host round trips in `zeroNyquist`: slower, not wrong.
    - Use the managed flavor only where the default does not fit (root research CLAUDE.md node table). This round it took
      1.13-1.70x the default's time.
  - **Validation** (from the same stored state; gate 1e-7 Ha/bohr on clusters with f > 1e-9; 50 GPU rows: 32 pass,
    16 FAIL, 2 undecided):
    - **Without fluid, nine cases** (harness labels: base N2 / O2 / CO, U1, U2_0, D1, N1, Z1U, P4b): the default GPU
      build matches the Mac to 1e-11 to 3e-9 at np 1 and np 4.
    - **Fluid cases that pass (default build):** the GLSSA13 + ions Al-O slab 1.5e-9; the CANDLE molecule 4e-8.
    - The managed build ran only D1, Z1U, the CANDLE molecule and the GLSSA13 slab among these, and is bitwise equal to
      the default there.
    - **CANDLE + ions slabs (Sc: Al-O, fixed N; Pc: Cu(111) + O, fixed mu):** every same-state solve row fails the
      1e-7 gate or stays undecided. Runs do not reproduce to 1e-7: no Mac pair meets it, and distinct GPU outputs are
      1.5e-7 to 1.1e-6 apart (one Sc pair 4.4e-8).
      - Mac against itself, same day: 0.6-2.2e-7 per level.
      - The same Mac binary, input and state on two days: 5.3-5.9e-7, one-sided on f < 1e-3.
      - GPU default against the same-day Mac: 1.2-2.9e-7.
      - Managed: two Sc outputs 1.1e-6 apart, one of them 8e-7 from the Mac. Every managed Sc run is farther from the
        Mac than any default run (≤ 1.9e-7). This is not shown to be managed-specific; it is unexplained.
      - The two days' Mac runs form two sets; which is nearer the exact derivative is unknown.
    - Mechanism not established. Untested: FFTW_MEASURE plan choice, and the FD step in getdVfluid.
    - Largest difference 6e-5 eV/Å per level, 1.4e-4 per cluster sum. No FD verdict in the density changed.
    - **Claim for CANDLE + ions slabs:** reproducible to ~6e-7 Ha/bohr per level (~3e-5 eV/Å) on the CPU and the
      default GPU build, and to ~1.1e-6 with the managed build (one Sc pair).
  - **Cost and memory on the 9-atom Pc slab** (110 bands, nbasis 11k; 4 A100):
    - Solve alone: 51 s, against 266 s on the Mac with 4 threads.
    - The analytic run costs 0.98 of a finite-difference pair (Mac 0.24).
    - Fluid slabs do not speed up with more processes. D1 without fluid gains 2.9x at np 4.
    - Peak per GPU: 1.3 GiB at np 4, 2.2 GiB at np 1, so it fits a 40 GB A100 without managed memory.
    - Production slabs are not tested. The solve needs 1.3-2.5x the SCF's memory, so a slab whose SCF already needs
      managed memory will not fit the solve on 40 GB (extrapolation).
- Grid registry (egg-box) bounds the DOF of SG15 at 40 / 160 Ha: a rigid translation of CO gives |dEps| up to 1.73e-3
  Ha/bohr (0.089 eV/Å), 4.8e-4 (0.025 eV/Å) at `elec-cutoff 40 320` (10 Å box), so it is mostly the density grid. It
  depends on the molecule: NF3 0.0094, NH3 0.0065 eV/Å at 40 / 160; GBRV 20 Ha NF3 0.0016. Reported as the grid
  uncertainty of the analytic value (user's decision 2026-12-17; no denser grid).
- Upstream bugs found, not fixed: `core/ScalarFieldArray.h:126` `operator-(const&, &&)` returns in2 - in1; perturb-test's
  dgradpsi check fails on random states by design (Cholesky vs symmetric orthonormalization); the die at
  `PerturbationSolver.cpp` ~129 names a nonexistent command (it is `perturb-minimize`). Found 2026-12-18: reading a
  fillings file (`initial-state` with `$VAR.fillings`) on a mesh whose weights are not binary fractions recomputes
  nElectrons as 8.000000000000002 and `ceil` in ElecInfo.cpp ~166-182 then demands one band more ("4 bands insufficient
  for 8 electrons") when nBands = occupied (the harness reads wavefunctions only: `wavefunction read`); ElecInfo.cpp:127
  (fillings-file range check) dies on one process only; `perturb/LinearSolver.h:240`'s stop message prints residualTol
  where it means residualDiffThreshold, and its MINRES has no best-iterate guard. Found 2026-12-18 (+U item): a ZrO2
  4x4x4 SCF (no U needed) with automatic symmetries and with `symmetries none` differs by 2.0e-6 Ha in Etot;
  perturb-test's testGradientIsZero read grad[0] on every process (segfault on MPI ranks without state 0; fixed on the
  branch, ce495c45) and testVPT reads atpos[1] of species 0 even when it has one atom (out of bounds; 636303ea stops
  after the diagnostic then); `perturb-minimize nIterations 0` returns before checkSupportedFeatures (no refusal; the
  solve then dies). Found 2026-12-19 (fluids item): LinearPCM zeroes the Nyquist planes of an even FFT grid only in the
  right-hand side (LinearPCM.cpp:67); gradient and divergence zero them in the operator, the ionic screening term
  kappa^2 does not, so there the operator is ~kappa^2 s / 4pi, nearly singular inside the cavity, and CG stalls at an
  absolute floor (~3.5e-18) and wanders: with ions on an even grid even the SCF's fluid solves hit the 400-iteration cap
  (GLSSA13 + ions, floor 3.3e-15). Not fixed (zeroing the planes in the operator changes every ion SCF); the branch's
  solveBest works around it in the response only (its inner solves run under logSuspend, PerturbationSolver.cpp
  ~1164: the summary line replaces their output). A `perturb-wavevector` run without `perturb-incommensurate-wavefunctions` dies "Error opening file
  '' for reading." (PerturbationInfo.cpp ~157-160, before checkSupportedFeatures).
