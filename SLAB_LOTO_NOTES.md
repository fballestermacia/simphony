# Slab LO-TO from bulk Born charges (branch `experimental/slab-loto`)

Working notes for this experimental branch. Not meant to be merged as-is.

## 1. What the code does now (slab path)

`ek_slab` (and `surfstat`, `fermiarc`, `ek_ribbon`) calls `FT_long_range_to_R` once per bulk
lattice vector `R` (`iR = 1..Nrpts`) and adds the result to `HmnR`:

```
D_LR(R) = (1/N_q) sum_{q != 0} D_Ewald(q) exp(-i q.R)
q on the grid n_i = -N_i..N_i  (default N_i = 11  ->  23^3 = 12167 q-points)
```

Then `ham_slab -> ham_qlayer2qlayer2_LOTO` adds a k_par-dependent term on top of that.

### Why it is slow
`D_Ewald(q)` does not depend on `R`, but it is recomputed inside the `R` loop.
Cost is `Nrpts x (2N+1)^3 x Ewald(q)` instead of `(2N+1)^3 x Ewald(q) + Nrpts x (2N+1)^3 x n_wann^2`.
For AgP2 (`Nrpts = 125`) that is a factor of about 125 thrown away.

### Problems found while reading (to be checked numerically)
1. **Grid double counting.** `n = -N..N` includes both `-b_i` and `+b_i` (the same point). A
   periodic DFT grid needs N distinct points per direction (e.g. `0..N-1`, or a centred set).
2. **q = 0 dropped.** The analytic (G != 0) part of `D_Ewald(q=0)` is finite and should be in the sum.
   Dropping it shifts every `D_LR(R)` by `D(0)/N_q`.
3. **Truncation.** `D_LR(R)` is periodic over the N1 x N2 x N3 supercell but kept only on the
   `Nrpts` vectors of the short-range IFCs. The 1/R^3 tail is cut at the IFC range, so the slab
   gets only an approximate LO-TO.
4. **`ham_qlayer2qlayer2_LOTO`:** `pos_cart_ic` is allocated and passed as `tau` to
   `long_range_phonon_interaction`, but never assigned (uninitialised atom positions). The
   resulting `D(k3d)` is the same for every `R` and is spread as `D/counter * e^{ik.R}/ndegen`,
   which is not a Fourier transform. It is also added on top of the LR already put into `HmnR`
   (double counting). The Gamma-point term `mat2` is the **3D** non-analytic term, which is the
   wrong limit for a slab.

## 2. Proposed method: layer-resolved 2D Ewald sum in mixed (k_par, z) space

Idea: never go through real space. Compute the dipole-dipole matrix of the *slab* directly, as a
2D-periodic system, for each in-plane k_par. All interlayer couplings are included (no
truncation), and the k_par -> 0 limit is the correct 2D one.

### Decomposition (same as QE `q2r`/`matdyn`)
`HmnR` holds short-range IFCs: `q2r` subtracted the Gaussian-damped rigid-ion term

```
D_LR(q)_{ka,k'b} = (4 pi e^2 / Omega) sum_G  (Z_k.K)_a (Z_k'.K)_b / (K.eps.K)
                   * exp(-K.eps.K / 4 alpha) * exp(i K.(tau_k - tau_k')),   K = q + G
```

with `alpha = 1` in units of (2 pi / a)^2 (the same as `long_range_phonon_interaction`).
In real space this is `-Z_k Z_k' : grad grad Phi(r)` with

```
Phi(r) = e^2 / sqrt(det eps) * erf(sqrt(alpha) Delta) / Delta,   Delta = sqrt(r . eps^-1 . r)
```

which is smooth at r = 0. So the slab Hamiltonian is

```
H_slab(k_par) = H_SR,slab(k_par)  [existing truncated build]  +  D_LR,slab(k_par)  [new]
```

and `D_LR,slab` has to use **the same alpha** for consistency. No real-space (erfc) Ewald part is
needed: that part is already inside the short-range IFCs.

### 2D Fourier transform of the damped kernel
Take eps = diag(eps_p, eps_p, eps_z) in the slab frame (z = surface normal). With
`K = |k_par + G_par|`, `s = sqrt(eps_p) K`, `zeta = z / sqrt(eps_z)`:

```
Phi~(K, z) = int dk_z/(2 pi) 4 pi e^2 / (eps_p K^2 + eps_z k_z^2) exp(-(...)/4 alpha) exp(i k_z z)
           = (e^2 / sqrt(eps_z)) (pi / s) [ e^{ s zeta} erfc( s/(2 sqrt a) + sqrt(a) zeta )
                                          + e^{-s zeta} erfc( s/(2 sqrt a) - sqrt(a) zeta ) ]
```

Check: for alpha -> infinity this gives `(2 pi e^2 / (sqrt(eps_p eps_z) K)) exp(-K |z| sqrt(eps_p/eps_z))`,
the screened 2D Coulomb kernel.

Then

```
D_LR,slab(k_par)_{ka,k'b} = (1/A) sum_{G_par} Z_{k,ga} Z_{k',db} T_gd(K_par, z_k - z_k')
                            * exp(i K_par . (tau_par,k - tau_par,k'))
T_gd: in-plane/in-plane  K_g K_d Phi~
      in-plane/z         i K_g d_z Phi~   (and Hermitian partner)
      z/z                -d_z^2 Phi~
```

All derivatives of the erfc expression are closed-form.

### Limits
- The `1/s` singularity at K_par -> 0 multiplies only a z-independent constant. That constant is
  killed by `K_g K_d` (in-plane) and by `d_z` (z components). So `D_LR,slab` is **continuous at
  Gamma**: no direction-dependent jump in the plane, and the in-plane LO splitting grows linearly in
  |k_par| (the 2D behaviour).
- The zz block at k_par = 0 is finite and non-zero, ~ `(4 pi e^2/eps_z) sqrt(alpha/pi) exp(-alpha z^2/eps_z)`
  summed over layers. This is the depolarising field, which gives the LO_z splitting of the slab at Gamma.
- ASR: subtract on-site `sum_k' D_LR,slab(k_par=0)_{k k'}`, as `rgd_blk` does in bulk. The sum now
  runs over the slab atoms, so it is a free-surface ASR for the LR part. This fits the
  `free-surface-asr` work.

### Cost
In a homogeneous medium `z_k - z_k'` depends only on the layer difference `dl = l - l'` and the
two basis atoms. So compute `(2 Nslab - 1) x n_at^2 x N_G,par` kernels per k_par and fill
`Hij(dl)` for `|dl| <= Nslab - 1` (the LR has no `ijmax` cutoff).
AgP2, Nslab = 10: 19 x 144 x ~100 ~ 3e5 erfc evaluations per k-point. That is milliseconds, with no
precomputation, against the current 125 x 12167 bulk Ewald sums.

### Next step: dielectric boundary (optional)
A homogeneous eps ignores the vacuum outside the slab. In mixed space the Green's function for
eps(z) = eps_inf inside and 1 outside is analytic (multiple images with r = (eps-1)/(eps+1)). The
image part is smooth for atoms inside the slab, so it can be summed in G_par without Ewald
splitting. It depends on z + z', so it breaks the layer-translation shortcut. This is the term
that produces Fuchs-Kliewer surface phonons.

### General eps (non-zero eps_xz, eps_yz)
Map with `r' = eps^{-1/2} r`: the 2D lattice maps to another 2D lattice. Rotate so its normal is
z' and apply the same formula with eps = 1. Implement the diagonal case first.

## 3. Status on this branch

Branch `experimental/slab-loto`, created from `main` after the merge of `free-surface-asr`.
Confirmed: `_phononTB_hr.dat` holds only short-range IFCs.

### Done
1. **Real-space path (`LOTO_slab_scheme = 'realspace'`, default).** `build_LR_real_space` /
   `set_LR_in_real_space` in `src/long_range_slab.f90` replace `FT_long_range_to_R`:
   - D_LR(q) is computed once per q (not once per (q, R))
   - periodic grid `q = n_i/N_i b_i`, `n_i = 0..N_i-1`, with q = 0 included. The old
     `n = -N..N`, `q = n/N b` covered two BZ periods with the boundary counted three times; the
     spacing is unchanged.
   - the q-points are split over the MPI processes
   - adding and removing the term is idempotent, so every caller (`ek_slab`, `ek_ribbon`,
     `surfstat`, `fermiarc`, `ek_bulk`) uses one flag-safe call
2. **`ham_qlayer2qlayer2_LOTO` and `ham_qlayer2qlayer_LOTO`** are now `set_LR_in_real_space(.true.)`
   plus the plain routine. The per-R bulk Ewald with uninitialised `pos_cart_ic`, the 1/counter
   spreading and the 3D Gamma term are gone.
3. **`LOTO_slab_scheme = 'ewald2d'`** (slabs only: `ham_slab`, so SlabBand, slab Wannier centres,
   slab Berry curvature, ...). `ham_slab_raw` builds the short-range slab from HmnR without LR and adds
   `slab_long_range_2d(k)` (section 2): all layer pairs, a general eps through the k_z shift,
   the LR ASR over the slab atoms, and mass weighting. Surface Green's functions (SlabSS, SlabArc) and
   ribbons still use `'realspace'`.

### Tests (AgP2 example, Nslab = 10, 250 k-points, serial)
- Bulk limit (`SIMPHONY_TEST_LR2D=1 pn.x`):
  `sum_n D(n) e^{i 2 pi theta n}` vs bulk `long_range_phonon_interaction` agrees to about 1.5e-8 on
  values of about 8e-3 (relative 2e-6, the e^-14 Ewald cutoff) at k_par = (0.13, 0.07), (0.02, 0),
  (0.31, 0.27). Exactly Hermitian. About 0.03 s for 401 layer differences.
- Timing of SlabBand_calc: old code 292 s; new code 14 s with either scheme. Building D_LR(R) takes
  0.36 s instead of about 290 s; the rest is diagonalisation and the global ASR.
- Bands: old vs realspace vs ewald2d agree within 0.05 THz (mean 5e-4 THz). AgP2 has small Born charges.
  Acoustic modes at Gamma are 1e-3 THz or below in all cases (global and free ASR).
- Al2ZnTe4 (Z* about 2, slab of the example): realspace vs ewald2d max |dE| = 0.22 THz. This slab
  has imaginary modes (about -1.1 THz) already in the short-range part. They are unrelated to the LR term.

### Still to do
- A strongly polar test case (e.g. a rocksalt or zincblende slab) to see the in-plane LO splitting
  that is linear in |k_par| and the LO_z splitting at Gamma. Compare the two schemes against a direct slab DFPT.
- Optional: dielectric-boundary (image) term, which gives Fuchs-Kliewer modes.
- Bulk routines other than `ek_bulk` (`ham_bulk_*` with LOTO) do not remove the real-space LR part.
  If a slab/ribbon/surface step runs first in the same execution, the LR is counted twice. This
  behaviour existed before this branch.
- alpha consistency: Simphony uses alpha = 1 in units of (2 pi/|a1|)^2, while QE's q2r uses
  (2 pi/celldm(1))^2. The two differ when |a1| != alat (e.g. fcc). The mismatch only leaves a
  short-range remainder, but it should be checked.
