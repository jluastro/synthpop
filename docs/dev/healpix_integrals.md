# Numerical integrals in SynthPop and how HEALPix changes them

- **Companion to:** [healpix_plan.md](healpix_plan.md), especially its
  section "Review: HEALPix impact on SynthPop's numerical integrals"
- **Code state described:** branch `healpix` at `0547640` (same core code as
  `version2` @ `13e4c57`)
- **Written:** 2026-12-30

This note does two things. Part A describes, at the level of arrays and
formulas, how SynthPop currently computes every integral that depends on the
shape of the field. Part B describes how each of those pieces would need to
change for HEALPix pixels, with proposed data structures, algorithms and
method signatures.

Numbers marked *(review)* come from the measurements in the plan's review
section. Numbers marked *(from code)* are worked out from the formulas in the
code, not measured. Everything else is design.

---

## Part A: How the integrals work today

### A1. Call graph

Every integral that depends on the field shape is reached from one call per
sightline:

```
SynthPop.process_location(l, b, field_shape, field_scale, ...)      synthpop_main.py:482
└─ update_location → Population.set_position(...)                   population.py:455
   ├─ PopulationDensity.update_location(...)                        _population_density.py:201
   │  ├─ make_density_grid_circle(...)   or   make_density_grid_box(...)
   │  │     → density_grid_vscaled, partial integrals, total_mass
   │  └─ adaptive zoom loop, then one rebuild at grid_resolution
   └─ extinction NaN check on the field outline                     population.py:505–520
└─ generate_fields → Population.generate_field()                    population.py:680
   ├─ get_mass_loss_for_option → estimate_average_mass_correction   population.py:573, 619
   ├─ get_n_star_expected(total_mass, ...)                          population.py:647
   ├─ total_stars = Poisson(n_expected / scale_factor)              population.py:781
   └─ loop over chunks:
      ├─ generate_stars → draw_random_positions(n)                  population.py:964;  _population_density.py:399
      ├─ generator.generate_star_at_location(positions, ...)
      └─ apply_extinction → extinction.get_extinctions(l, b, d)     population.py:1128
```

Each of the 12 Huston2026 populations has its own `PopulationDensity`
object, and each builds its own grid for every field. Nothing is shared
between populations, even though the geometry (the sightlines and distances)
is the same for all of them.

### A2. The quantity being integrated

For a field Ω on the sky, the population "mass" is

$$
M = \int_\Omega d\Omega \int_{d_\mathrm{min}}^{d_\mathrm{max}} \rho\big(r(d,\ell,b),\ \phi(d,\ell,b),\ z(d,\ell,b)\big)\, d^2\, \mathrm{d}d .
$$

- `ρ` is `PopulationDensity.density(r, phi_rad, z)`, in galactocentric
  cylindrical coordinates. `coord_trans.dlb_to_rphiz` handles the warp and
  the `l_gal_cen`, `b_gal_cen` offset of the Galactic Center. In Huston2026
  that offset is (−0.056°, −0.046°), which is why the NSC sits 0.07° from
  (0°, 0°).
- What `M` means depends on `density_unit`:
  - `"mass"`: evolved mass, M☉;
  - `"init_mass"`: initial mass;
  - `"number"`: a star count, despite the attribute name `total_mass`.
- The distance range is `[0, max_distance]`, except for populations that set
  `max_gc_dist`: today only `density_from_grid`, used by the Huston2026 NSC
  and NSD. For those it is `R0 ± 1.05·max_gc_dist`, where `R0 = sun.gal_dist`
  ([_population_density.py:236–239](../../synthpop/modules/population_density/_population_density.py#L236)).
  - NSC grid: `max_gc_dist` = 0.01 kpc, so `d ∈ R0 ± 10.5 pc`.
  - NSD grid: `max_gc_dist` = 1.0 kpc.

### A3. The circle grid (`make_density_grid_circle`, line 323)

**Coordinates.** Each point is a distance `d`, a position angle `ψ`
(`st_dir`, 0 to 2π) and an angular radius `ϱ` (`st_rad`, 0 to the field
radius) around the field center.

**Node counts.** Let Δ be `current_grid_resolution` in kpc, starting at
`initial_grid_resolution = max(0.01, grid_resolution)` (line 95), and let
`R_res = min(R0, d_max)`. Then:

| Axis | Nodes | Spacing |
|---|---|---|
| `d` | `max(ceil((d_max − d_min)/Δ) + 1, 51)` | uniform |
| `ψ` | `max(ceil(R_res · ϱ_max / Δ), 50)` | uniform in ψ |
| `ϱ` | `max(ceil(R_res · (ϱ_max − ϱ_min) / Δ), 25)` | uniform in √ϱ, so denser toward the outer edge |

**Array layout.** `np.meshgrid(d, ψ, ϱ)` uses the default `'xy'` indexing,
so every 3-D array has shape **`(n_ψ, n_d, n_ϱ)`**. This matters when
reading the axis numbers below.

**From offsets to sky positions.** Each node becomes an offset
`Δl = ϱ sin ψ`, `Δb = ϱ cos ψ`. `rotate_00_to_lb` treats `(Δl, Δb)` as a
longitude and latitude on a sphere, then rotates (0, 0) onto the field
center (`R_z(l) · R_y(b)`). The result goes through `dlb_to_rphiz` into
`density()`.

**Volume element and integration** (lines 352–357):

```
vol_elem               = d² · sin(ϱ)                         (n_ψ, n_d, n_ϱ)
density_grid_vscaled   = ρ · vol_elem
density_int_st_rad     = trapz over ϱ  (axis 2)  →  (n_ψ, n_d)
density_int_st_dir     = trapz over ψ  (axis 0)  →  (n_d,)
total_mass             = trapz over d            →  scalar
```

`d² sin ϱ dϱ dψ dd` is the exact volume element for **geodesic** polar
coordinates around the center. The nodes, however, are placed as
`(Δl, Δb) = (ϱ sin ψ, ϱ cos ψ)` and then rotated. That is not the same map:
the angular distance from the center is not exactly ϱ. The mismatch grows as
ϱ², and the total is off by 0.07% at 7.5° and 0.3% at 14.6° *(review)*.

**Resolution bookkeeping.** After a build, `current_grid_resolution` is set
to the largest physical node spacing:
`max(Δd, Δψ · ϱ_max · R_res, Δϱ_outer · R_res)`. The ψ term is an arc
length at the outer edge, but n_ψ was chosen from the radius `R_res · ϱ_max`,
not from the circumference `2π R_res ϱ_max`. For a full circle the ψ arc
spacing is therefore about **2π·Δ**, which exceeds the requested resolution
whenever n_ψ is above its floor of 50. That holds for field radii larger than
about 3.5° at R0, which includes nside ≤ 16 pixels *(from code)*. For those
fields, the final "zoom to required resolution" rebuild (lines 275–279)
always runs when `total_mass > 0`, so the full grid is built at least twice
*(review: "builds the same grid twice")*.

### A4. The box grid (`make_density_grid_box`, line 359)

- **Coordinates:** `d`, `Δl` and `Δb`, uniform in each, at least 50 / 40 /
  40 nodes. The array shape is `(n_Δl, n_d, n_Δb)`.
- **Mapping:** through `rotate_00_to_lb`, as for the circle.
- **Volume element** (line 387):
  `d² · cos(b_grid_ravel · π/180)`. `rotate_00_to_lb` already returns
  `b_grid_ravel` in radians, so the extra `π/180` makes the argument tiny and
  the cosine about 1 *(review)*.
  - The correct factor is `cos(Δb)`, the latitude in the rotated frame where
    the grid is uniform.
  - Removing only the extra `π/180` would give `cos(b)` at the true latitude.
    That is wrong too, and halves the mass at b = 60°.
- **Integration:** trapezoid over `Δb` (axis 2) → `density_int_b`
  `(n_Δl, n_d)`, then over `Δl` (axis 0) → `density_int_l` `(n_d,)`, then
  over `d`.

### A5. The adaptive zoom loop (`update_location`, lines 241–321)

The loop is the same for both shapes:

1. Build the grid at Δ = `initial_grid_resolution`.
2. If `total_mass > 0`, find the first and last non-zero index along each of
   the three axes and pad each by one node.
3. While any of those bounds lies inside the grid, shrink the grid to the
   bounds and rebuild. On each pass Δ becomes
   `max(Δ/3, Δ · (dmax_idx − dmin_idx)/n_d)`.
4. If Δ is still coarser than `required_grid_resolution`, rebuild once at
   the required resolution.

Consequences:

- **Zero stays zero.** If no node lands inside a compact population, then
  `total_mass == 0` and step 2 is skipped. The population is reported as
  absent.
  - The NSC has a scale radius `a0` = 5.9 pc, and its grid extends to
    r = 10 pc, which is 0.07° at R0.
  - Near the outer edge of a 7.5° field, the ψ arc spacing is about
    `2π/107 × 0.13 rad` ≈ 0.44° *(from code)*.
  - So an NSC that sits at a pixel corner falls between nodes. This is the
    "three of four pixels return zero" result *(review)*.
- **IndexError.** In the circle branch, line 265 clips `dmax_idx` to
  `len(density_grid_d_pts)` instead of `len(...) − 1`. If the non-zero region
  reaches the last distance node, the next line's
  `density_grid_d_pts[dmax_idx]` is out of range. Some nodes catch the NSC
  but not the whole of it, so the loop is entered and crashes *(review)*.
- **Analytic profiles never trim.** Exponential and sech² profiles are never
  exactly zero, so for disks the loop does not shrink the grid. Only
  `max_gc_dist` populations and floating-point underflow produce zeros.
- **Minimum node counts set the grid for small fields.** At nside 32 and 64,
  the floors of 50 × 25 angular nodes decide the grid, not Δ. This gives
  about 1% scatter per pixel for a constant density *(review)*.

### A6. From mass to a star count (`population.py`)

1. **Average initial mass per star:**
   `average_imass_per_star = imf.average_mass(min_mass, max_mass)`.
2. **Evolved-to-initial mass ratio** `av_mass_corr`, chosen by
   `lost_mass_option` (see A8).
3. **Expected star count,** `get_n_star_expected` (line 647). Intended
   behavior:

   | `density_unit` | Expected count |
   |---|---|
   | `number` | `total_mass` |
   | `init_mass` | `total_mass / average_imass_per_star` |
   | `mass` | `total_mass / (average_imass_per_star · av_mass_corr)` |

   The second test is an `if`, not an `elif`, so for `number` the `else`
   branch overwrites the count with `total_mass / (avg · corr)` *(review;
   confirmed in code)*. This affects `gums_bar` and `besancon2003_bulge`.
   (`estimate_field`, line 522, handles `number` correctly. Only
   `generate_field` uses the buggy helper.)
4. **Stars to draw:**
   `total_stars = np.random.poisson(n_star_expected / scale_factor)`
   (line 781).

The count is linear in `total_mass`, so an error in the mass integral is the
same relative error in the expected number of stars. A 22% mass error means
22% too many stars.

Under `lost_mass_option: 3`, `check_field` (line 1037) recomputes the count
after the first batch, from the evolved masses it actually produced. It
still multiplies by the same `total_mass`.

### A7. Position sampling (`draw_random_positions`, line 399)

This inverts the same grid in three conditional steps, shown here for the
circle (the box is identical with Δl and Δb). It draws `chunk_size`
(250,000) stars at a time.

1. **Distance.** Take the cumulative trapezoid of `density_int_st_dir(d)`,
   draw `u·C_total`, and locate the cell with `searchsorted`.
2. **Position angle.** Interpolate `density_int_st_rad[:, d_lo]` and
   `[:, d_hi]` linearly to the star's `d`. This gives an `(n_ψ, n_stars)`
   array. Take its cumulative sum along ψ and invert it.
3. **Angular radius.** Interpolate `density_grid_vscaled[ψ, d, :]` bilinearly
   from the four surrounding `(ψ, d)` nodes. This gives an `(n_stars, n_ϱ)`
   array. Take its cumulative sum along ϱ and invert it.
4. Map `(ϱ, ψ) → (Δl, Δb) → (l, b)` with `rotate_00_to_lb`. Wrap `l` to
   (−180°, 180°] if `|l_center| < 90°` (line 643). Compute `x, y, z`.

**Inversion inside a cell.** Inside a cell `[x₁, x₂]` the density is taken
as linear, `ρ(t) = ρ₁ + (ρ₂ − ρ₁)t`. The fraction of the cell's mass below
`t` is then

$$
u = \frac{\rho_1 t + \tfrac12(\rho_2-\rho_1)t^2}{\tfrac12(\rho_1+\rho_2)}
\quad\Rightarrow\quad
t = \frac{\sqrt{\rho_1^2 + u(\rho_2^2-\rho_1^2)} - \rho_1}{\rho_2-\rho_1}.
$$

When `ρ₁ = ρ₂` the code falls back to `t = u` (`flat_mask`). The trapezoid
cell mass `½(ρ₁ + ρ₂)Δx` is exactly the integral of this linear density, so
the sampler inverts the piecewise-linear density exactly. **Any error in the
grid is therefore reproduced faithfully in the sampled positions.**

**Memory.** Steps 2 and 3 allocate `n_stars × n_ψ` and `n_stars × n_ϱ`
arrays, several of each. At 250,000 stars and about 100 nodes, each array is
about 200 MB *(from code)*. This is why positions are drawn in chunks.

### A8. The mass-loss ratio (Monte Carlo, `estimate_average_mass_correction`, line 573)

- The function draws `N_av_mass` (50,000) positions from the current field's
  grid and generates stars there. Only the first four position components are
  passed on.
- It returns `Σ m_evolved / Σ m_initial`.
- Under `lost_mass_option: 1` the first value is cached in
  `self.av_mass_corr` and reused for every later field.
- So the ratio depends on which field runs first, and on the state of the
  global random generator at that moment. If age or metallicity depend on
  position, the field itself also matters.

### A9. Extinction

`apply_extinction` (line 1128) calls `extinction.get_extinctions(l, b, d)`
on each chunk of stars. What happens next depends on the map:

| Map | Method | Where the field shape matters |
|---|---|---|
| `galaxia_3d` | Interpolates a 3-D (l, b, log r) table and a 2-D Schlegel table at each star. Negative `l` is wrapped to [0, 360). | Not at all. Each star is looked up on its own. |
| `surot` | Interpolates a 2-D map at each star, with optional 3-D projection. | Not at all, but the map covers only the bulge. |
| `lallement2019/2022` | Integrates the differential extinction cube along a ray in steps of `dr` (1 pc). If `per_sightline=True` (the default), it uses **one ray** along `(mean(l), mean(b))` of all stars in the call, and interpolates in distance. Otherwise it traces one ray per star. | Strongly. Every star in a chunk gets the extinction of the mean sightline. |
| `gums` | Lallement inside its cube, scaled by the Marshall map beyond it, plus 10% random scatter per star. It inherits `per_sightline=True`. | Same as Lallement. |

Two problems with the mean sightline for large pixels:

- The averaging uses a plain `np.mean(l_deg)`. For a pixel that straddles
  l = 0°, with longitudes in [0°, 360°), the mean lands near 180°: **the
  opposite side of the sky**.
- With `per_sightline=False`, memory is about `n_stars × (d_max/dr)` floats.
  At 250,000 stars and 25,000 steps that is around 50 GB *(from code)*, so
  forcing per-star rays is not a practical fix.

Before any stars are drawn, `set_position` also tests the map for NaN along
the field outline at `max_distance`: 361 points for a circle, 360 for a box.

---

## Part B: What changes for HEALPix

### B1. Principle: integrate on the HEALPix hierarchy itself

In NEST ordering, the four children of pixel `p` at `nside` are pixels
`4p, 4p+1, 4p+2, 4p+3` at `2·nside`. At depth `k`, the descendants of `p`
are the contiguous range `[p·4^k, (p+1)·4^k)` at `nside·2^k`. All of them
have **exactly equal area** `ΔΩ = 4π / (12·(nside·2^k)²)`, and they **tile
the parent exactly**.

So the angular part of the integral becomes a sum over sub-pixels, with no
mask and no edge error:

$$
M_\mathrm{pix} \approx \sum_{j} \Delta\Omega_j \int_{d_\mathrm{min}}^{d_\mathrm{max}} \rho(d, \ell_j, b_j)\, d^2\, \mathrm{d}d ,
$$

where `(ℓ_j, b_j)` is the center of sub-pixel `j`. This is the midpoint rule
in angle. Its error per sub-pixel is of order `h²·∂²ρ/∂θ²`, where `h` is
the sub-pixel size. The volume element is exactly `d² dΩ dd`, so the circle
and box volume-element problems (A3, A4) do not arise.

**Why thin disks near the plane need small sub-pixels.** `thin_disk_1` has a
sech² profile with scale height 61 pc at the Sun and 36 pc inside 4.5 kpc.
At 8 kpc toward the bulge, 36 pc subtends 0.26°. One of 1,024 sub-pixels of
an nside=8 pixel is nside 256, which is 0.23° across. The sub-pixel is
therefore about one scale height wide, which is consistent with the −3.8%
residual *(review)*. The reference used 16,384 sub-pixels (0.06°), which
resolves it.

### B2. Data structures for one pixel

`PopulationDensity` holds the sub-pixel set as flat arrays, so that
sub-pixels at different depths can be mixed after refinement (B4):

| Attribute | Shape | Meaning |
|---|---|---|
| `hpx_nside` | `(n_sub,)` int64 | nside of each sub-pixel (may differ after refinement) |
| `hpx_ipix` | `(n_sub,)` int64 | NEST index at that nside |
| `hpx_domega` | `(n_sub,)` | `4π / (12·hpx_nside²)` in sr |
| `hpx_l`, `hpx_b` | `(n_sub,)` | sub-pixel centers in degrees (Galactic) |
| `density_grid_d_pts` | `(n_d,)` | distance nodes (existing name kept) |
| `hpx_col` | `(n_sub, n_d)` | `ρ(d, ℓ_j, b_j)·d²` |
| `hpx_col_cum` | `(n_sub, n_d)` | cumulative trapezoid of `hpx_col` along `d` |
| `hpx_mass` | `(n_sub,)` | `hpx_domega · hpx_col_cum[:, -1]` |
| `total_mass` | scalar | `hpx_mass.sum()` (existing name kept) |

Memory at 1,024 sub-pixels and 2,500 distance nodes (10 pc over 25 kpc): each
`(n_sub, n_d)` array is 20 MB. Measured for the masked grid: 3.2 GB *(review)*.

The layout is `(n_sub, n_d)`, with sub-pixels first. This is a deliberate
change from the `'xy'` meshgrid layout. It makes the distance inversion in
B5 a row-wise operation.

### B3. Distance grid

- **Range:** the existing logic is kept: `[0, max_distance]`, or
  `R0 ± 1.05·max_gc_dist`.
- **Resolution:** a new `distance_resolution`, separate from the angular
  setting.
  - Default 10 pc.
  - Never coarser than 50 pc. Toward the poles, `thin_disk_1` is off by 15%
    at 100 pc steps *(review)*.
  - For `max_gc_dist` populations, keep the existing floor of 51 nodes. That
    gives about 0.4 pc steps for the NSC, which is needed because the NSC
    spans only ±10.5 pc in distance.
- **Optional trimming:** drop distance ranges whose share of the cumulative
  mass is below a small tolerance (for example 10⁻⁶ of the pixel's mass). This
  replaces the "zoom to non-zero" logic, which never trims analytic
  profiles. It changes the mass by at most that tolerance, so the tolerance
  must be recorded.

### B4. Adaptive refinement in angle

**Starting set.** All descendants of the pixel at depth `k₀`. For example,
`k₀ = 5` gives 1,024 sub-pixels.

**Refinement test.** For each sub-pixel, compute the mass of its four
children (four extra columns of `n_d` each). Refine sub-pixel `j`, that is,
replace it by its children, when

$$
\big|M_j - \textstyle\sum_c M_c\big| > \varepsilon_\mathrm{rel}\, M_j
\quad\text{and}\quad
M_j > \varepsilon_\mathrm{abs}\, M_\mathrm{pix}.
$$

Repeat until no sub-pixel qualifies or `k_max` is reached. The difference
`|M_j − Σ M_c|` is also an error estimate, so the summary table can report
an estimated integration error for each pixel.

An alternative criterion: refine the sub-pixels with the largest estimated
error first, until the total estimated error is below `ε·M_pix`. This puts
the work where the mass is.

**Always refine around the Galactic Center.**

- The center is at `(l_gal_cen, b_gal_cen)`, with `θ_GC ≈ 0.07°` in
  Huston2026. It is always 0.07° from a corner shared by four pixels.
- Any sub-pixel within a few times `a0/R0` ≈ 0.04° of it should be refined
  down to about 0.01°. That is nside ≈ 8192, whose pixels are 0.43′ across.
- `hp.query_disc(nside_sub, vec_gc, radius, inclusive=True, nest=True)`
  finds the sub-pixels to refine at each level.
- This is the step that recovered the NSC to 1.3% *(review)*.

**Cull with `max_gc_dist`.**

- For a population with `max_gc_dist = R_gc`, no mass lies more than
  `θ_max = arcsin(1.05·R_gc / R0)` from the Galactic Center. That is 0.07°
  for the NSC and about 7.4° for the NSD.
- Before evaluating any density, intersect the pixel with the disc
  `query_disc(nside, vec_gc, θ_max, inclusive=True)`. A pixel outside it has
  `total_mass = 0` with no work at all.
- Inside the pixel, skip sub-pixels outside the disc the same way.
- This also removes most of the cost of the NSC and NSD over the whole sky.

**The remaining 1.3% for the NSC** did not shrink with finer settings
*(review)*. Candidates to check, none tested yet:
1. The reference "full NSC mass" may be computed differently, for example
   from the analytic total `M` instead of the integral of the gridded
   density.
2. `density_from_grid` interpolates linearly between grid points 0.1 pc
   apart. Near a cusp (γ = 0.71), that integrates differently from the
   underlying profile.
3. The NSC grid ends at r = z = 10 pc and is filled with zeros beyond, which
   cuts off part of the profile.

### B5. Drawing positions

The drawing order follows the integral: sub-pixel, then distance, then a
position inside the sub-pixel.

1. **Sub-pixel.**
   `j = searchsorted(cumsum(hpx_mass), u·total_mass)`. This is exact, because
   the sub-pixels carry the masses that were integrated.
2. **Distance along column `j`.** Reuse the existing in-cell inversion from
   A7, applied to row `hpx_col[j]`.
   - To vectorize it without an `(n_stars, n_d)` array, concatenate the
     normalized cumulative rows with an offset:
     `F = (hpx_col_cum / hpx_col_cum[:, -1:]) + arange(n_sub)[:, None]`,
     then flatten.
   - `F` is non-decreasing, so one `searchsorted(F, j + u)` finds each
     star's cell, and `idx − j·n_d` is its distance index.
   - Zero-mass sub-pixels are never chosen in step 1, so their rows (which
     would divide by zero) are never used. Mask them to avoid NaNs.
3. **Position inside the sub-pixel.** This needs no rejection and is
   uniform by construction.
   - Descend to `nside_fine = 2^29`, the largest nside that healpy supports.
     Its pixels are about 0.4 mas across.
   - Pick a uniformly random descendant:
     `child = ipix_j · 4^m + randint(0, 4^m)`, with
     `m = 29 − log2(nside_j)`.
   - Return `pix2ang(nside_fine, child, nest=True, lonlat=True)`.
   - The descendants have equal areas, so this is uniform in solid angle to
     0.4 mas. `ipix · 4^m < 12·(2^29)² ≈ 3.5·10¹⁸` fits in int64.
4. **Coordinates.** `l` comes out in [0, 360). Then
   `x, y, z = coord_trans.dlb_to_xyz(d, l, b)`, as now.

Uniform placement within a sub-pixel matches the midpoint rule used for the
mass: both treat the density as constant across the sub-pixel at a given
distance. The plan's original idea of rejecting stars against `ang2pix`
around a bounding circle is no longer needed.

**Memory:** `O(n_stars)` per chunk, plus the flattened `F`
(`n_sub · n_d`), instead of `O(n_stars · n_ψ)`.

### B6. Extinction: one sightline per sub-pixel

The sub-pixels are a natural grid of sightlines. Proposed extension of the
extinction API:

```python
def extinction_on_sightlines(self, l_deg, b_deg, d_pts):
    """
    Extinction along a set of sightlines at a set of distances.

    Parameters
    ----------
    l_deg, b_deg : numpy array, shape = [n_sub]
        Sightline directions in degrees (Galactic).
    d_pts : numpy array, shape = [n_d]
        Distances in kpc.

    Returns
    -------
    ext : numpy array, shape = [n_sub, n_d]
        Extinction (self.A_or_E_type) at each sightline and distance.

    Notes
    -----
    The default implementation evaluates extinction_in_map on the
    (n_sub, n_d) mesh. Maps that integrate along rays (Lallement, GUMS)
    override it to integrate each sightline once.
    """
```

- **Per pixel:** build the `(n_sub, n_d)` table once. Then, for each star,
  interpolate in distance along its own sub-pixel's row. This requires
  `draw_random_positions` to also return the sub-pixel index `j` of each
  star.
- **Lallement and GUMS:** one ray per sub-pixel costs
  `n_sub × (d_max/dr)` = 1,024 × 25,000 ≈ 2.6·10⁷ lookups per pixel. This
  is independent of the number of stars, and it removes both the mean-`l`
  error and the 50 GB per-star alternative.
  - GUMS's 10% random scatter per star stays per star.
- **`galaxia_3d`:** keep the per-star lookup, which is already cheap and
  exact.
- **The NaN check in `set_position`:** test the sightline table (or
  `hp.boundaries` points) instead of a circle outline.
- **Interim fix,** if `per_sightline=True` is kept anywhere: replace
  `np.mean(l_deg)` with a circular mean,
  `arctan2(mean(sin l), mean(cos l))`.

### B7. Mass-loss ratio

- Compute `av_mass_corr` **once per population, before the pixel loop**.
  Use its own generator, seeded from
  `SeedSequence([random_seed, popid, "av_mass_corr"])`.
- Draw its test positions from a mass-weighted all-sky set, not from
  whichever pixel runs first. For example, use the per-pixel `total_mass` at
  nside=4, which is cheap.
- Write the value into the run metadata and the per-pixel summary, and let a
  job that processes a subset of pixels **read** it instead of recomputing
  it. Then splitting pixels across jobs gives identical results.
- `lost_mass_option: 2` (recompute per field) should either be refused in
  HEALPix mode or use a per-pixel seed.

### B8. Star counts

- Fix `get_n_star_expected` (`if` → `elif`) before HEALPix work starts, so
  that the per-pixel expected counts are right for `number` densities.
- The rest of A6 does not change: `n_expected` comes from `total_mass`, then
  `Poisson(n_expected / scale_factor)`.

### B9. `center_cone` mode

- Scaling a small cone up by the area ratio `Ω_pix/Ω_cone` is badly biased
  near the plane: 10× too much mass for `thin_disk_1` at nside=8 *(review)*.
- The sub-pixel mass integral is cheap (B10). The correct weight is
  therefore **`M_pix / M_cone` for each population**, computed from the
  pixel integral without drawing any stars.
- With that weight, `center_cone` gives correct counts per pixel but still
  places stars only near the pixel centers.
- Its remaining advantage is a smaller star-generation cost for the same
  number of output stars. `pixel` mode with a larger `scale_factor` achieves
  the same thing.
- **Recommendation:** keep `center_cone` only as a debugging aid, or drop
  it.

### B10. Cost

Density evaluations per population per pixel *(from code)*:

| Scheme | Angular nodes | Distance nodes | Evaluations | Builds |
|---|---|---|---|---|
| Masked circle grid, 10 pc, nside 8 | ≈ 6.6·10³ *(review)* | ≈ 2,500 | ≈ 1.6·10⁷ | at least 2 (A3) |
| Sub-pixels, k₀ = 5 | 1,024, plus refinement and 4 children each for the error test | 2,500 at 10 pc, or 500 at 50 pc | ≈ 2.6·10⁶ to 1.3·10⁷ | 1 |

Further savings:

- **Share the geometry across populations.** Compute
  `(r, φ, z) = dlb_to_rphiz(d, ℓ_j, b_j)` for the pixel's base sub-pixel
  grid once, and pass it to every population's `density()`. This needs a
  small cache at the `SynthPop` level, or a module-level cache keyed on
  `(nside, hpix, d_pts)`. Populations with their own distance range (the NSC
  and NSD) keep their own grid.
- **Culling with `max_gc_dist`** (B4) removes the NSC and NSD from almost
  every pixel.
- **Match the tolerance to decimation.** The integral only needs to be good
  relative to the Poisson noise of what is drawn. With `N_gen` stars per
  pixel, the noise is `1/√N_gen`. At `N_gen` ≈ 100 that is 10%, so a
  sub-percent integral is already more than enough for the catalog. The
  per-pixel summary of expected mass and counts is a product in its own
  right, though, and should meet a fixed tolerance (for example 0.5%) no
  matter how heavily the stars are decimated. **Decision needed:** a single
  tolerance, or two (one for the summary, one for sampling).

---

## Part C: Code changes, method by method

### C1. Fix first, independent of HEALPix

| Where | Change |
|---|---|
| `_population_density.py:265` | Clip `dmax_idx` to `len(...) − 1`, as in the other branches. |
| `_population_density.py:387` | Use `cos(Δb)` from the rotated-frame grid (`db_grid`), not `cos(b)`. |
| `_population_density.py`, circle | Choose `n_ψ` from the circumference (`2π·R_res·ϱ_max/Δ`), so the resolution check is honest and the extra rebuild disappears. Optionally place nodes in true geodesic polar coordinates to remove the ϱ² volume-element error. |
| `population.py:650` | `if … 'init_mass'` → `elif`. |
| `update_location` zoom | Do not trust `total_mass == 0` from a coarse grid when the population has `max_gc_dist` and the field intersects its disc. Refine first. This fixes the off-center NSC for ordinary circle fields too. |

Each of these gets a regression test: the off-center NSC circle fields from
the review, a constant-density box at high latitude, and a `number`-density
population.

### C2. New: `synthpop/synthpop_utils/healpix_utils.py`

Pure functions with no SynthPop state, each with a NumPy-style docstring:

```python
def descendants(nside, ipix_nest, depth):
    """NEST descendants of each pixel at nside·2**depth.
    Returns (nside_child, ipix_child) as flat int64 arrays."""

def subpixel_centers(nside_arr, ipix_arr, frame='galactic'):
    """Centers (l_deg, b_deg) of mixed-order NEST pixels, converted to
    Galactic coordinates if frame != 'galactic'."""

def pixels_in_disc(nside_arr, ipix_arr, l0_deg, b0_deg, radius_deg):
    """Boolean mask: which mixed-order pixels intersect a disc
    (inclusive)."""

def random_points_in_pixels(nside_arr, ipix_arr, rng):
    """Uniform random (l_deg, b_deg) inside each given pixel, by drawing a
    random NEST descendant at nside 2**29 (no rejection)."""

def pixel_boundary(nside, ipix_nest, step=8, frame='galactic'):
    """Boundary points (l_deg, b_deg) for extinction validity checks."""
```

### C3. `PopulationDensity` (`_population_density.py`)

- `update_location(...)`: a new `field_shape == 'healpix'` branch that takes
  `(nside, hpix_nest)` from the `Field` record (plan §1). It calls:
- `make_density_grid_healpix(d_min, d_max, nside_arr, ipix_arr)`: fills the
  B2 arrays for a given sub-pixel set.
- `refine_healpix_grid(eps_rel, eps_abs, k_max)`: the B4 loop, including the
  forced Galactic Center refinement and the `max_gc_dist` culling.
- `draw_random_positions(n_stars)`: a new `'healpix'` branch implementing
  B5. It returns the existing 6-tuple, and stores the sub-pixel index of each
  star in `self.last_draw_subpix` for the extinction table (B6). Returning a
  7th value instead would require changing every caller.
- An optional `geometry` argument (precomputed `r, φ, z`) for the
  shared-geometry saving in B10.

### C4. `Population` (`population.py`)

- `set_position`: accept the `Field` record. In HEALPix mode, skip the
  `field_scale` unit conversion. Build the extinction sightline table, and
  check it for NaN instead of the circle or box outline.
- `apply_extinction`: in HEALPix mode with a ray-integrating map,
  interpolate the sightline table using `population_density.last_draw_subpix`
  and the star distances.
- `estimate_average_mass_correction`: accept an explicit RNG and a set of
  test positions, and accept a precomputed value (B7).
- Add `hpix` and `weight` columns. Write per-population rows to the pixel
  summary: `total_mass`, the estimated integration error, `n_expected`,
  `n_generated` and the number of sub-pixels used.

### C5. Extinction maps (`modules/extinction/`)

- `ExtinctionMap.extinction_on_sightlines`: a default implementation in
  `_extinction.py`.
- Lallement 2019/2022 and GUMS: override it with a vectorized cumulative sum
  along each sightline.
- The circular-mean fix for `per_sightline=True` (B6).

### C6. Tests (`synthpop/tests/test_healpix.py`)

These are the plan's tests 1–8, with these specifics for the integrals:

- **Exact tiling:** for every pixel at nside 4 and 8, the descendants at
  depth 3 have areas that sum to the parent's area to machine precision, and
  `ang2pix` of each descendant's center returns the parent.
- **Constant density:** mass equals `ρ·Ω_pix·(d_max³ − d_min³)/3` within
  10⁻⁶. This catches volume-element errors, which sub-pixels should remove
  entirely.
- **Galactic Center:** the four pixels that meet at (0°, 0°) together give
  the NSC and NSD masses of a large circle centered on the Galactic Center,
  to the agreed tolerance. Each of the two pixels that hold the NSC is
  non-zero.
- **Thin disk:** `thin_disk_1` mass at (nside 8, b = −4.8°) converges to
  within ε as `k_max` increases, and the estimated error falls below ε.
- **Uniform placement:** for a constant density, the drawn `(l, b)` inside
  one pixel pass a uniformity test on the sphere, such as counts in the
  descendants at depth 4 against a multinomial.
- **Extinction:** for a toy dust disk, the sightline-table extinction matches
  per-star ray integration within the sub-pixel resolution, including a pixel
  that straddles l = 0°.

---

## Part D: Open items

1. Find the cause of the remaining 1.3% for the NSC (B4) before choosing the
   Galactic Center refinement depth.
2. Choose the tolerances: `ε_rel`, `ε_abs`, `k₀`, `k_max`, and whether the
   summary table and the sampling use the same tolerance (B10).
3. Decide whether to share geometry across populations now or later. It is
   an optimization, and it touches the `SynthPop` ↔ `Population` interface.
4. Measure the real cost per pixel of the sub-pixel scheme with all 12
   Huston2026 populations. The table in B10 counts evaluations; it is not a
   timing.
5. Decide what to do with `center_cone` (B9).
