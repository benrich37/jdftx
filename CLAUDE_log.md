# CLAUDE_log.md: history and detail moved out of CLAUDE.md

This file lives beside `CLAUDE.md` on the orphan branch `claude-md`, under the same rules (never on a code branch,
ignored locally, saved and loaded by the same aliases). Claude Code does not load it. It holds what a notes review
moved out of `CLAUDE.md`, so that a session need not read it before a task (the user's `/dream` rules, 2026-11-16):
the long detail behind results whose headline is still in `CLAUDE.md`, older dated entries, and superseded statements.
- `CLAUDE.md` is the current state. Where the two differ, `CLAUDE.md` wins: text here is as it stood when it was moved.
- Two parts, each newest first: "Detail of current results" (still valid; read the section a task needs) and
  "History" (superseded or finished; read only to learn how something came about).
- Add to it; do not rewrite what is already here. New notes are written to `CLAUDE.md`, never here.
- Text below is verbatim from `CLAUDE.md` unless it is marked *(note added ...)*. Observations belong to the machine
  and date they name ("Notes stay machine-aware" in the `CLAUDE.md` banner).

## Detail of current results (moved 2026-12-29 by a notes review on the Mac; from `CLAUDE.md` at claude-md `efc11f92`)

### analytic_dof reference (Mac and Perlmutter, 2026-12-17 to 2026-12-27): the full branch section

*(note added 2026-12-29: this is the whole `analytic_dof` section as it stood on 2026-12-27. `CLAUDE.md` now holds the
code state, the core run, a headline per option and the rules. Stale when moved:
(1) the first bullet's worktree `jdftx_analytic_dof` is at b2a59f5a, not 63dfb7f5;
(2) `perturb-static` is merged into `analytic_dof` (the static bullet's header says it is not; its later lines say it is);
(3) the kpts / plusU / fluid calc trees left `~/calcs_local` for the Ext4TB drive on 2026-12-22 (manifest
`~/calcs_local/storage_survey_2026-12-22/move_2026-12-22/manifests/E1_dof_papers.tsv`);
(4) `analytic_dof/debug/advisor/` is `analytic_dof/debug_round_2026-12-23/advisor/`;
(5) the list of the 15 priority molecules omits ClF (crawfish `analytic_compare.csv` has it);
(6) the fluids bullet's "cause not established" for MnH q1 b10 is answered by the debug round bullet;
(7) the branch `analytic_dof_symfix` 5ea6a205 of 2026-12-28 is later than all of this and is not described.)*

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

### lowdin_dumps (Mac, 2026-11-13 and 2026-11-14): band-sum convergence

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

### Alpine (2026-12-11): upstream 77f17c04 CPU build and SG15 solvated runs on CPU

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

### Alpine (2026-11-19): build and ctest detail of the three b1829b81 builds

- **Results (2026-11-19): all three builds pass ctest 11/11 (47 checks)**; each build's `STATUS` says `status=tested`
  with the job id. All are `-O3 -DNDEBUG`, with 0 `not found` in `ldd` from `env -i` and their own `libjdftx*.so`.
  - CPU: `make -j8` 67 s on acompile. ctest at 4 ranks x 4 threads (`srun --mpi=pmi2`, EPYC 7543) took 428 s (job 36008737).
    The `checkpoint` test's direct (singleton) `jdftx` start inside a batch job works.
  - GPU / gpu-managed: `make -j16` 123 s / 157 s on an `acpu` node (no GPU needed). `cuobjdump`: SASS sm_80, sm_89, sm_90 plus
    compute_90 PTX. ctest with one process on an A100 MIG 3g.20gb slice took 188 s / 236 s (jobs 36008744 / 36008745);
    `gpuInit: Found compatible cuda device 0 'NVIDIA A100-PCIE-40GB MIG 3g.20gb'`. Managed memory works on a MIG slice.

### mbook2019 / SMAL (2026-11-05 and 2026-11-06): A/B table against upstream, the unexplained pyjdftx timing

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
  - *Unexplained, here only:* at 1x8 (one process, 8 threads) pyjdftx ran 18 s against the CLI's 23 s on the same input (3 reps each,
    0.71 vs 0.96 s per SCF cycle, 5x fewer minor page faults). At 4x2 the two are the same. Ruled out: library binding (LD_DEBUG), the
    env's libstdc++, the MPI thread level and the glibc mmap threshold. On this 2-atom cell 1x2 (9.4 s) is also faster than 1x8, so
    threading overhead dominates tiny systems. *2026-11-06:* not seen on molecules: on glycinate (gas and solvated) pyjdftx = CLI
    to <1% with the same page-fault counts, so it only matters for tiny cells.

### Anvil (Anvil session, 2026-11-05 and 2026-11-06): checks of the first versioned build `build-gpu-eff-4fe71c77`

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

### Porting the build channels to another cluster, and choosing node types (for the Anvil agent; Perlmutter session, 2026-11-05)

*(note added 2026-12-29: Alpine got the channel system on 2026-11-21. Anvil still has no prod root. The Perlmutter
queue numbers here are from 2026-11-01 to 11-03.)*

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

### efficiency_testing (Perlmutter, 2026-10-24 to 2026-11-03): GPU results, D3 speedup tables, status notes

*(note added 2026-12-29: of the "Next steps" list, 1 and 2 are still open, 3 is answered by the 2026-11-03 status at
the end of this section, 4 and 5 were carried out. The D3 write-up is no longer at the end of `efficiency_notes.md`.
The account `m5414_g` used here must not be used for regular-QOS jobs: `~/vs/research/CLAUDE.md`, "Submitting to
Perlmutter".)*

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

## History (moved 2026-12-29 by a notes review on the Mac; from `CLAUDE.md` at claude-md `efc11f92`)

### lowdin_dumps (Mac, 2026-11-13 to 2026-12-07): how the dump got its present form

*(note added 2026-12-29: merged upstream as PR #462, `77f17c04`, 2026-12-08, with the `AOmatrices` variable committed as
`204b9f26`; "uncommitted" below is the state on the date each note names. `~/Desktop/jdftx_crawfish_edits` is now
`~/Desktop/desktop backup/jdftx_crawfish_edits`.)*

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

### mbook2019 / SMAL (2026-11-05 to 2026-11-14): which build was the default, the b1829b81 switch and its A/B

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

### Anvil (Anvil session, 2026-11-05): the state then, the perlstuff pulls, the accrue-limit reading, the job hold

*(note added 2026-12-29: production moved to `build-gpu-eff-4fe71c77` on 2026-11-10 and to `build-gpu-projv2-b1829b81`
on 2026-11-16 (`CLAUDE.md`, Anvil). The 66 jobs held on 2026-11-05 are no longer held: the queue seen over ssh on
2026-12-29 has 67 pending jobs with reasons Priority / Resources and none with `JobHeldUser`. The first reading of the
accrue limit below, "4 of a user's pending jobs", is corrected in the same bullet to per account.)*

A working GPU build lives in `/anvil/projects/x-chm260113/Software/JDFTx/`: `anvil-env.sh` (modules),
`run-cmake-gpu.sh` (cmake), `build-gpu/`, and `examples/gold_sp/asubmit.sh` (a job script known to work). Its
`jdftx-git` clones upstream `shankar1729/jdftx` (not the fork) at `52548a96` (2026-07-13), with `CudaAwareMPI=OFF`.
Those files are the ground truth; the notes below explain why they look the way they do. This is a shared group
directory, so ask before rebuilding in place.
- This build predates `544d0e78`, so it ignores `JDFTX_GPU_SYNC_MPI`. It is also built without `CudaAwareMPI`,
  which the race described above requires. Pull `544d0e78` or later before rebuilding with `CudaAwareMPI=yes`.
> because that job ran before the switch. The two bullets below that name `build-gpu` as production are 2026-11-05 state.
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

### Perlmutter (2026-11-05): how the channel hook reached perlStuff master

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

### Banner (2026-10-21 to 2026-12-29): the intro, the save rule and the setup block before `CLAUDE_log.md` existed

> **This file lives only on the orphan branch `claude-md`.** Never commit it to `master` or any code branch, so it
> can't end up in PRs from this fork. Each clone ignores it locally (`/CLAUDE.md` in `.git/info/exclude`, not
> `.gitignore`), and you must never add it with `git add -f`. Claude Code agents on several machines share it
> through `origin/claude-md`, so keep it in sync:
> - **After every edit, save and push:** `git save-claude-md "what changed" && git push origin claude-md`.
>   `save-claude-md` commits the working-tree file to `claude-md` without switching branches. Both aliases are
>   local to each clone's `.git/config`; if `git save-claude-md` says "not a git command", run the setup below.
> ```bash
> git fetch origin claude-md:claude-md
> grep -qxF /CLAUDE.md .git/info/exclude || echo /CLAUDE.md >> .git/info/exclude
> git config alias.load-claude-md '!git show claude-md:CLAUDE.md > CLAUDE.md && echo "CLAUDE.md restored from claude-md"'
> git config alias.save-claude-md '!f() { parent=$(git rev-parse --verify -q refs/heads/claude-md) || { echo "no local claude-md branch (git fetch origin claude-md:claude-md)"; return 1; }; blob=$(git hash-object -w CLAUDE.md) || return 1; if [ "$blob" = "$(git rev-parse claude-md:CLAUDE.md)" ]; then echo "CLAUDE.md unchanged; nothing to save"; return 0; fi; tree=$(printf "100644 blob %s\tCLAUDE.md\n" "$blob" | git mktree) && commit=$(git commit-tree "$tree" -p "$parent" -m "${1:-Update CLAUDE.md}") && git update-ref -m "save-claude-md" refs/heads/claude-md "$commit" "$parent" && echo "claude-md -> $(git rev-parse --short "$commit"); push with: git push origin claude-md"; }; f'
> git load-claude-md
> ```
