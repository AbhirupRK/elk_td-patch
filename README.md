# Elk Patch — Instantaneous-Eigenbasis TDDFT Snapshot

**Tested on Elk 11.2.3.** Check the patches carefully for other versions.

With this **Elk** patch, one can compute **time-resolved linear optical properties**, such as the dielectric tensor $\varepsilon_{ij}(\omega, t)$ and the optical conductivity $\sigma_{ij}(\omega, t)$, during or after a real-time TDDFT simulation (**Task 460**). It captures two effects:

1. **Instantaneous band-structure renormalization** from the time-dependent Kohn–Sham potential $V_{\text{KS}}(\mathbf{r}, t)$, the magnetic field $\mathbf{B}_{\text{KS}}(\mathbf{r}, t)$ and the vector potential $\mathbf{A}(t)$.
2. **Non-equilibrium band occupations** projected onto the instantaneous renormalized eigenstates.

The real-time propagation itself is unchanged. Note, however, that snapshots are written whenever Elk's observable-output flag `ttswrite` is set, and that flag is **on by default** (`ntswrite = 500 1`). See [Controlling when snapshots are written](#controlling-when-snapshots-are-written).

---

## What This Modification Does

During real-time TDDFT (`task = 460`), Elk builds and diagonalizes the instantaneous Hamiltonian $H(t)$ in the ground-state second-variational basis at every time step, inside `src/timestep.f90`. At the time steps where `ttswrite = .true.`, this version writes a synchronized snapshot of the instantaneous eigenbasis at $t = \texttt{times(itimes)}$. The snapshot is taken before the step that propagates the system to $t + \Delta t$, so the potential, the A-field and the time-dependent orbitals all refer to the same time.

| Output file                  | Quantity                                        | Description                                                                                                                                                                                                                                                                                                                                                  |
| :--------------------------- | :---------------------------------------------- | :----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `EVALSV_INST_TSxxxxxxxx.OUT` | $\tilde{\varepsilon}_{i\mathbf{k}}(t)$          | Eigenvalues of the full minimal-coupling Hamiltonian, $H(t) + \tfrac{1}{2}\lvert\mathbf{A}(t)/c\rvert^2$. Elk's `genhmlt` omits this constant term; the mod adds it so the energies share the zero of `EFERMI.OUT` (see [During vs. after the laser pulse](#during-vs-after-the-laser-pulse)). All states in a degenerate group get the group's mean energy. |
| `EVECSV_INST_TSxxxxxxxx.OUT` | $\lvert\tilde{\varphi}_{i\mathbf{k}}(t)\rangle$ | Instantaneous eigenstates, expanded in the $t = 0$ first-variational basis.                                                                                                                                                                                                                                                                                  |
| `OCCSV_INST_TSxxxxxxxx.OUT`  | $\tilde{F}_{i\mathbf{k}}(t)$                    | Non-equilibrium occupations projected onto the instantaneous eigenstates (see below).                                                                                                                                                                                                                                                                        |
| `PMAT_INST_TSxxxxxxxx.OUT`   | $\tilde{\boldsymbol{\pi}}_{mn\mathbf{k}}(t)$    | Velocity (kinetic-momentum) matrix elements in the instantaneous eigenbasis: $\tilde{\boldsymbol{\pi}} = \tilde{U}^\dagger\,\mathbf{p}\,\tilde{U} - \tfrac{1}{c}\mathbf{A}(t)\,\mathbb{1}$, where $\mathbf{p}$ is Elk's ground-state momentum matrix (scissor-corrected if `scissor` ≠ 0).                                                                   |

Here `xxxxxxxx` is the 8-digit zero-padded time-step index `itimes`.

### Projected occupations and degenerate states

The projected density matrix in the instantaneous eigenbasis is

$$\tilde{\rho}_{il}(t) = \sum_j f_{j\mathbf{k}}\,\langle\tilde{\varphi}_{i\mathbf{k}}(t)\vert\phi_{j\mathbf{k}}(t)\rangle\langle\phi_{j\mathbf{k}}(t)\vert\tilde{\varphi}_{l\mathbf{k}}(t)\rangle ,$$

where $\phi_{j\mathbf{k}}(t)$ are the time-dependent Kohn–Sham orbitals and $f_{j\mathbf{k}}$ are their (fixed) ground-state occupations.

- **Non-degenerate states:** $\tilde{F}_{i\mathbf{k}} = \tilde{\rho}_{ii}$.
- **(Near-)degenerate groups** (eigenvalues within `epsdeg` = $10^{-5}$ Ha of each other): the eigensolver's basis inside the group is arbitrary, so the diagonal of $\tilde{\rho}$ would be arbitrary too. The mod therefore diagonalizes $\tilde{\rho}$ within each group and rotates the eigenvectors of that group to match. The eigenvalues of that block become the occupations. All four snapshot files use this rotated basis.
  - Every state in a group is given the group's **mean energy**. Elk builds the potential matrix in `genhmlt` from single-precision wavefunctions, so a symmetry or Kramers degeneracy comes out split by numerical noise ($\sim 10^{-7}$ Ha or more). Once the occupations within a group differ, Task 121's interband term $(\tilde{F}_i - \tilde{F}_j)/e_{ji}$ would turn that noise into a huge spurious response. With equal energies, $e_{ji} = 0$ and Elk skips the pair (`abs(eji) > 1.d-8`), just as it does for degenerate pairs in equilibrium.
  - In collinear spin-polarized runs, groups never mix the spin-up and spin-down blocks.
  - This matters most for Kramers pairs with spin–orbit coupling.
  - The result does not depend on the eigensolver's choice of basis, and $\sum_i \tilde{F}_{i\mathbf{k}} = \sum_j f_{j\mathbf{k}}$.

### Why Task 120 is no longer needed

$\tilde{\boldsymbol{\pi}}$ is obtained by rotating the ground-state `PMAT` already used in the propagation. That is exactly what Task 120 would compute from `EVECSV_INST`, because the matrix elements are linear in the eigenvector coefficients. Writing it directly brings two benefits:

- **Scissor:** Elk's scissor correction to the momentum operator is carried consistently, and only once.
- **Intraband:** the diagonal (intraband) elements contain the kinetic momentum $\mathbf{p} - \mathbf{A}/c$ while the field is on.

---

## Applying the patch

The mod is distributed as `TD_Instant-EB.patch`, made against unmodified Elk. Apply it from the top-level Elk directory (the one containing `src/`), then rebuild as usual:

```bash
cd elk-x.x.x
patch -p0 -F0 --dry-run < TD_Instant-EB.patch   # check that it applies cleanly
patch -p0 < TD_Instant-EB.patch
make
```

To revert the mod: `patch -p0 -R < TD_Instant-EB.patch`.

---


## How to Use

### Step 1: Run the ground state and real-time TDDFT (Task 460)

Run the usual workflow: ground state (`task = 0`, with `tshift = .false.`), laser pulse (`task = 450`), then TDDFT (`task = 460`).

Snapshots are written at the steps that satisfy `mod(itimes-1, ntswrite(1)) == 0` **and** (`itimes == 1` **or** `itimes >= ntswrite(2)`). For example,

```text
ntswrite
 500 1000
```

writes snapshots at `itimes = 1, 1001, 1501, 2001, ...`.

### Step 2: Set up a snapshot analysis directory

For each time step `xxxxxxxx` you want to analyze, create a separate directory and copy the following files into it.

1. **From the Task 460 run directory:**
   - `elk.in`, with the same k-mesh, `reducek`, `nempty`, spin settings, `tstime` and `dtimes` as Task 460, and with **`scissor = 0`**
   - the species `.in` files
   - `EFERMI.OUT`
   - `AFIELDT.OUT`. This is **always required**, even if `reducek = 0`: its presence selects the A-field-reduced k-set and sets `tevecsv = .true.`.
   - `AFSPT.OUT`, only if `tafspt = .true.`

2. **The snapshot files for step `xxxxxxxx`, renamed:**
   ```bash
   cp EVALSV_INST_TSxxxxxxxx.OUT  analysis_dir/EVALSV.OUT
   cp OCCSV_INST_TSxxxxxxxx.OUT   analysis_dir/OCCSV.OUT
   cp PMAT_INST_TSxxxxxxxx.OUT    analysis_dir/PMAT.OUT
   ```

3. **Only for Task 320** (TDDFT linear response), which needs the wavefunctions:
   ```bash
   cp EVECSV_INST_TSxxxxxxxx.OUT  analysis_dir/EVECSV.OUT
   cp STATE.OUT EVECFV.OUT        analysis_dir/
   ```
   `EVECFV.OUT` must be the file **present after Task 460**. At $t = 0$, `tdinit` regenerates `EVECFV.OUT`, `EVALFV.OUT`, `EVALSV.OUT` and `EVECSV.OUT` on the A-field-reduced k-set. A copy saved from Task 0 only works if the A-field does not lower the symmetry; otherwise Elk stops with "differing vectors". `STATE.OUT` is not modified by Task 460.

   **Exchange–correlation kernel:** with the adiabatic LDA kernel (`fxctype = 3`, or the default `fxctype = -1` when `xctype = 3`), Elk evaluates $f_{\text{xc}}$ from the $t = 0$ density in `STATE.OUT`, not from $\rho(t)$. RPA (`fxctype = 0` or `1`), the long-range kernel (`200`) and the bootstrap kernels (`210`, `211`) do not use the density.

`EVECSV_INST` (and `EVECFV.OUT`) are written to and read from `scrpath`. The `EVALSV`, `OCCSV` and `PMAT` files live in the current directory.

### Step 3: Compute the renormalized optics (Task 121)

In `analysis_dir/elk.in`, set

```text
tasks
 121
```

and run `elk` in `analysis_dir`. **Do not run Task 120.** It would overwrite `PMAT.OUT` with the plain momentum $\mathbf{p}$, without the $-\mathbf{A}/c$ term or the scissor correction. Task 121 writes `EPSILON_ij.OUT` and `SIGMA_ij.OUT` for that snapshot.

Tasks 122 (MOKE) and 320 use the same setup. Task 125 (non-linear optics) reads the same files, but its formulas have **not been validated** for non-equilibrium occupations.

---

### Verification Test ($t = 0$ Sanity Check)

When `ntswrite(1) > 0`, a fresh Task 460 run always writes a snapshot at `itimes = 1` (`*_INST_TS00000001.OUT`). Running Steps 2–3 on `TS00000001` reproduces a ground-state Task 121 to rounding error, provided that:

- $\mathbf{A}(t_1) = 0$, i.e. `afieldt(:,1) = 0`. In that case $H(t_1)$ is exactly diagonal, because Elk builds `kmat` as $\mathrm{diag}(\varepsilon) - \langle V_{\text{GS}}\rangle$.
- `rndevt0 = 0`.
- `scissor = 0`, in both the TDDFT run and the reference.
- The reference uses **the same reduced k-set**. Make a copy of the post-460 directory, then `cp OCCSV_TD.OUT OCCSV.OUT`, because the `OCCSV.OUT` there is still the file from Task 0, written on the Task-0 (unperturbed) k-set. That set is reduced with the full crystal symmetry, so it usually has fewer k-points than the A-field-reduced set. Then run tasks `120` and `121` in that copy. The Task-120 warning is expected and harmless here.

Rotations within degenerate groups do not change $\varepsilon_{ij}(\omega)$.

---

## Important Notes & Caveats

### Controlling when snapshots are written
Snapshots use Elk's existing `ttswrite` flag. They are therefore written at the same steps as Elk's optional time-step outputs (RHO plots, TDDOS, LSJ, JTK, XRMK). The defaults (`ntswrite = 500 1`) mean **every Task 460 run writes snapshots** at step 1 and every 500 steps. Setting `ntswrite(1) = 0` disables both the snapshots and those optional outputs; the basic observables (energies, currents, A-field) are still written.

**Disk usage per snapshot**, roughly:

| File | Size |
| :--- | :--- |
| `EVECSV_INST` | $n_k\,n_{\text{st}}^2 \times 16$ B |
| `PMAT_INST` | three times that of `EVECSV_INST` |
| `EVALSV_INST`, `OCCSV_INST` | small |

### Multi-node MPI and `scrpath`
Do not set `scrpath` to a node-local path (like `/tmp/`) in multi-node MPI runs. Otherwise each node writes its k-point records to its own local `EVECSV_INST_TSxxxxxxxx.OUT`. Leave `scrpath` unset (the default is the current directory), or point it to a shared filesystem.

### `AFIELDT.OUT` acts as a switch
Any of the tasks 120, 121, 122, 125 or 320 run in a directory that contains `AFIELDT.OUT` will:
- use the A-field-reduced k-set,
- use `EVECSV.OUT`, and
- refuse a nonzero `scissor`.

For an ordinary ground-state optics calculation, remove or rename `AFIELDT.OUT`.

### During vs. after the laser pulse
While $\mathbf{A}(t) \neq 0$, the snapshot describes field-dressed (Houston) eigenstates. Their diagonal velocity elements include $-\mathbf{A}/c$. Their energies include the constant $\tfrac{1}{2}\lvert\mathbf{A}/c\rvert^2$ term. The Bloch Hamiltonian with a uniform field satisfies $\tfrac{1}{2}(\mathbf{p}+\mathbf{k}-\mathbf{A}/c)^2 + V = H_{\mathbf{k}-\mathbf{A}/c}$, so with this term the snapshot energies at $\mathbf{k}$ are the field-free bands at $\mathbf{k}-\mathbf{A}/c$, on the same energy scale as `EFERMI.OUT`. Without it (Elk's `genhmlt` alone), every level would sit $\tfrac{1}{2}\lvert\mathbf{A}/c\rvert^2$ too low relative to the Fermi energy, which for a strong pulse can exceed `swidth`. The term cancels in all transition energies; it matters only where energies are compared with `efermi` (intraband smearing, `emaxrf` windows). After the pulse ends ($\mathbf{A}(t) = 0$), the snapshot reflects only the renormalized Kohn–Sham potential $V_{\text{KS}}[\rho(t), \mathbf{m}(t)]$.

### Intraband (Drude) term in Task 121
The plasma frequency uses the diagonal elements of $\tilde{\boldsymbol{\pi}}$, which are correct during the pulse. However, Elk's `dielectric.f90` still weights them with the smearing function around the **equilibrium** `efermi`, and `swidth` sets both the smearing width and the Drude damping. For strongly non-thermal snapshots, set `intraband = .false.` and use only the interband response.

### Scissor correction
If you use `scissor` ≠ 0 in Task 460, the snapshot eigenvalues and velocities already contain it. The analysis run must have `scissor = 0`; the modified `init0` enforces this.

### Spin-dependent A-field (`tafspt`)
The spin-dependent part of the coupling is **not** included in $\tilde{\boldsymbol{\pi}}$ or in the energy shift.

### Symmetry
Unfolding to the full k-mesh in Task 121 (done by `getpmat` with the symmetries that leave $\mathbf{A}(t)$ invariant) assumes the time-dependent state keeps that symmetry. This holds for `rndevt0 = 0`. Random initial vectors break it.

### Timing relative to Elk's own outputs
The snapshot at index `itimes` is taken before propagation, at exactly `times(itimes)`. Elk's observables and `_TS` files with the same index are computed from the orbitals after propagation, i.e. one $\Delta t$ later.

### Degeneracy tolerance
`epsdeg = 1.d-5` Ha is a parameter in `writetsinst`. It must be larger than the single-precision noise in `genhmlt`, which grows with the size of the potential matrix elements, and much smaller than `swidth`. Energies shift by at most `epsdeg`/2 when a group is set to its mean.

### Near-crossings with unequal occupations
Two physically distinct states with `epsdeg` $< \lvert e_{ji}\rvert \ll$ `swidth` and $\tilde{F}_i \neq \tilde{F}_j$ still give a large $(\tilde{F}_i - \tilde{F}_j)/e_{ji}$ term in Task 121. That comes from Elk's interband formula itself, not from the snapshot. If you see spikes at low $\omega$, check for such pairs. If they turn out to be noise-split degeneracies, increase `epsdeg`.

### Level of theory
This snapshot approach works at the independent-particle (RPA without local fields) level. It captures band renormalization, Pauli blocking, population inversion and excited-state interband transitions. It neglects coherences between states of different energy, as well as dynamical local-field effects. Choosing the basis that diagonalizes $\tilde{\rho}$ inside each degenerate group means no coherences are neglected *within* a group.

---

## Modified Source Files

Only two files in `src/` are modified. No `Makefile` changes or new source files are needed.

1. **`src/timestep.f90`**
   - After the overlap matrix $c_{ij} = \langle \tilde{\varphi}_{i\mathbf{k}}(t) \vert \phi_{j\mathbf{k}}(t) \rangle$ is computed, and before propagation to $t + \Delta t$, it calls `writetsinst` whenever `ttswrite` is `.true.`.
   - `writetsinst` is an internal subroutine (after `contains`). It writes the four snapshot files.
   - The routine works on local copies only. The arrays used for propagation are passed `intent(in)`, so **the TDDFT propagation is unchanged**.
   - `EVECSV_INST` is written directly to disk under `!$OMP CRITICAL(u206)` in Elk's `putevecsv` record format. `PMAT_INST` is written directly to disk under `!$OMP CRITICAL(u230)` in the `putpmat` format. Both bypass the RAM disk and the `wrtdisk` setting.

2. **`src/init0.f90`**
   - For tasks `120, 121, 122, 125, 320`, it checks whether `AFIELDT.OUT` is present in the run directory. If it is:
     - It calls `readafieldt`, sets `tafieldt = .true.`, zeros `afindt` and sets `tevecsv = .true.`. This makes the symmetry-reduced k-point set match the Task 460 run, and makes Elk use `EVECSV.OUT` even for spin-unpolarized runs.
     - For tasks 121, 122, 125 and 320, Elk **stops if `scissor` ≠ 0**, because the snapshot already contains the scissor correction.
     - For task 120, it prints a warning: a snapshot analysis should use `PMAT_INST` instead.
   - If `AFIELDT.OUT` is absent, these tasks behave exactly as in unmodified Elk v11.2.3.

---

## Acknowledgments
Developed with assistance from Claude (Anthropic) and Gemini (Google) for drafting and refactoring. All changes were reviewed and tested by the maintainer.
