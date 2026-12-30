# HEALPix support: plan

- **Branch:** `healpix` (from `version2` @ `13e4c57`)
- **Status:** Draft. Nothing is implemented yet. A review of the numerical
  integrals (2026-12-30) changes parts of the design: see
  [Review: HEALPix impact on SynthPop's numerical integrals](#review-healpix-impact-on-synthpops-numerical-integrals).
- **Started:** 2026-12-18

## Goal

Let SynthPop generate the **whole sky** in one configured run. Tile the sphere
with HEALPix pixels and sample each pixel **sparsely**, so that a full-sky
catalog runs in minutes to hours instead of days. The output must carry enough
bookkeeping (pixel index, weights, per-pixel expected counts) that a user can
turn the sparse sample back into all-sky number counts, maps, and rates.

Non-goals for now: full-density all-sky catalogs, and changes to any
population model.

## How fields work today

One run is a loop over `(l, b)` sightlines, each processed on its own:

- `Parameters.location_generator()`
  ([synthpop_control.py:232](../../synthpop/synthpop_utils/synthpop_control.py#L232))
  builds `(l, b)` pairs from `l_set` / `b_set`, as a product or as `"pairs"`.
- `SynthPop.process_all()` → `process_location()`
  ([synthpop_main.py:482](../../synthpop/synthpop_main.py#L482),
  [:570](../../synthpop/synthpop_main.py#L570)) calls `update_location()`, then
  `generate_fields()`, then post-processing, and writes **one file per
  sightline**.
- `Population.set_position()`
  ([population.py:455](../../synthpop/population.py#L455)) converts
  `field_scale` to degrees. It then calls
  `PopulationDensity.update_location()` and **asserts** that the extinction
  map is finite on the field boundary at `max_distance`
  ([population.py:515](../../synthpop/population.py#L515)).
- `PopulationDensity.update_location()`
  ([_population_density.py:201](../../synthpop/modules/population_density/_population_density.py#L201))
  builds a 3-D (distance × angle × angle) density grid for a `circle` field
  (polar offsets around the center) or a `box` field (Δl, Δb offsets). It
  integrates the grid for `total_mass` and refines it adaptively down to
  `grid_resolution` (10 pc by default).
- `draw_random_positions()`
  ([:399](../../synthpop/modules/population_density/_population_density.py#L399))
  draws positions by CDF inversion on that grid. `rotate_00_to_lb()` then
  rotates the offsets to the field center, so any `(l, b)` works, poles
  included.
- `scale_factor` already decimates stars: `total_stars =
  Poisson(n_expected / scale_factor)`
  ([population.py:781](../../synthpop/population.py#L781)), and the output
  filename gets a `_scaled` suffix.

So the core already works for any direction on the sphere. What is missing is
(1) a way to name a sightline by HEALPix pixel, (2) a field shape that matches
a pixel, (3) bookkeeping for weights and pixels, and (4) a lower cost per
field, which dominates once sampling is decimated.

## Two kinds of decimation

"Heavily decimated" can mean two different things. The plan supports both,
and they can be combined.

| | **Stellar decimation** (`pixel` mode) | **Spatial decimation** (`center_cone` mode) |
|---|---|---|
| What is sampled | The whole HEALPix pixel | A small cone of radius `r` at each pixel center |
| How it is decimated | `scale_factor` ≫ 1 (e.g. 1e4–1e6) | Area ratio Ω_cone / Ω_pix (and optionally `scale_factor`) |
| Star weight | `scale_factor` | `scale_factor × Ω_pix / Ω_cone` |
| Sky positions | Continuous over the sky | Clustered at pixel centers |
| Bias | None, apart from grid integration error | Large where density varies non-linearly across the pixel (low \|b\|, bulge edge) |
| Code change | New `healpix` field shape in `PopulationDensity` | A location generator and bookkeeping only |
| Density-grid cost | Grows with pixel size (see Performance) | Small and fixed per field |

**Recommendation:** build `center_cone` first, because it needs almost no
changes to the core and gives an end-to-end all-sky pipeline quickly. Then
make `pixel` mode the default for science use, since it is unbiased.

HEALPix sizes for reference:

| nside | N_pix | Pixel size | Max pixel radius | Area (deg²) |
|------:|------:|-----------:|-----------------:|------------:|
| 4 | 192 | 14.7° | 14.6° | 214.9 |
| 8 | 768 | 7.3° | 7.5° | 53.7 |
| 16 | 3072 | 3.7° | 3.8° | 13.4 |
| 32 | 12288 | 1.8° | 1.9° | 3.4 |
| 64 | 49152 | 0.9° | 0.95° | 0.84 |

## Proposed configuration

The new keys go in the existing `SIGHTLINES` block. In HEALPix mode,
`l_set` / `b_set` are ignored.

```json
"SIGHTLINES": {
    "field_shape": "healpix",
    "healpix_nside": 16,
    "healpix_nest": false,
    "healpix_frame": "galactic",
    "healpix_pixels": null,
    "healpix_sample": "pixel",
    "field_scale": 0.05,
    "field_scale_unit": "deg"
}
```

- `healpix_pixels`: `null` means the whole sky. A list, or a `[start, stop]`
  range, selects a subset, so that jobs can be split across processes or
  cluster array tasks.
- `healpix_sample`: `"pixel"` (stellar decimation) or `"center_cone"`
  (spatial decimation). `field_scale` is used only for `center_cone`, where it
  is the cone radius.
- `healpix_frame`: `"galactic"` by default. `"icrs"` is optional, for survey
  footprints. The pixel centers and boundary vertices are converted to `(l, b)`
  with astropy, and the pixel-membership test runs in the chosen frame.
- New `output_filename_pattern` keys: `{nside}` and `{hpix}`. The default in
  HEALPix mode becomes `{name_for_output}_nside{nside}_hpx{hpix:06d}`.

`healpy` (1.20.1) and `astropy_healpix` (2.0.1) are both installed in the
`py314` environment. **Recommendation:** use `healpy` as an optional
dependency, imported only when `field_shape == "healpix"`.

## Design

### 1. Location generator and pixel plumbing

- Add a HEALPix branch to `location_generator()` that yields
  `(l_deg, b_deg, hpix)` for each selected pixel, using
  `hp.pix2ang(nside, ipix, nest, lonlat=True)`. Convert the frame if needed.
- `process_all()` / `process_location()` must accept and pass on `hpix`.
  The cleanest way is a small `Field` record (center, shape, scale, `hpix`,
  `nside`) passed through `update_location()` → `set_position()` →
  `PopulationDensity.update_location()`, instead of adding more positional
  arguments.
- `update_location()` logs `field_scale` with `:.3e`
  ([synthpop_main.py:216](../../synthpop/synthpop_main.py#L216) onward). That
  breaks when `field_scale` is `None` or a tuple, so it must handle the
  HEALPix case.

### 2. `pixel` mode: new `healpix` field shape in `PopulationDensity`

> **Update (2026-12-30):** the review found that the masked grid below gives
> errors up to 22% per pixel near the plane and misses the NSC. It recommends
> nested HEALPix sub-pixels instead, with no rejection step. Steps 1–4 are
> kept here for the record.

1. **Bounding grid.** Reuse `make_density_grid_circle()` centered on the
   pixel center. Its radius is the distance to the farthest pixel vertex
   (from `hp.boundaries`) plus a small margin, not the global
   `max_pixrad`.
2. **Mask.** Evaluate `hp.ang2pix` at every grid node and set
   `density_grid_vscaled = 0` outside the pixel. `total_mass` then
   approximates the mass inside the pixel. The existing adaptive "zoom to
   non-zero region" loop keeps working on the masked grid.
3. **Draw.** Invert the CDF on the masked grid exactly as for `circle`, then
   **reject** stars that fall outside the pixel (they come from interpolation
   at the boundary cells) and redraw until `n_stars` lie inside. This keeps
   `draw_random_positions()`'s contract of exactly `n_stars` positions.
4. **Mass error at edges.** Masking at nodes gives an integration error at
   the pixel edges of order (grid spacing / pixel size). Measure it with the
   test in Validation. If it is too large, replace the node mask with a
   sub-sampled fractional coverage per cell.
5. **Extinction check.** In `set_position()`, test points along the pixel
   boundary from `hp.boundaries(nside, ipix, step=…)` instead of a circle or
   box outline.
6. **Longitude convention.** Today, `l` is wrapped to (-180, 180] when
   `|l_center| < 90`
   ([_population_density.py:643](../../synthpop/modules/population_density/_population_density.py#L643)).
   For all-sky output, `l` should be in [0, 360) everywhere, or the
   convention should be documented. Membership tests use the unwrapped
   coordinates.

### 3. `center_cone` mode

This is the existing `circle` field at each pixel center with radius
`field_scale`. Only bookkeeping is new: the `hpix` and `weight` columns, and
the per-pixel summary.

### 4. Bookkeeping and output

- **Per-star columns:** `hpix` and `weight`, the number of real stars each
  generated star stands for.
- **Per-pixel summary table:** one row per pixel and population, with `hpix`,
  `l`, `b`, `total_mass`, `n_expected`, `n_generated`, `weight` and the
  run time. It is written even when no stars are drawn, so maps of expected
  counts exist even for very sparse runs. This is also the main validation
  product.
- **Combined output.** For thousands of pixels, write one combined table
  (parquet or HDF5) plus the per-pixel summary, rather than thousands of CSV
  files. `CombinedCsv` post-processing is a starting point but is CSV-only.
  Make per-pixel files optional.
- **Seeds.** For each pixel, derive the seed from
  `SeedSequence([random_seed, nside, hpix])` and re-seed at the start of
  `process_location`. Results then do not depend on how pixels are split
  across jobs. The code uses global `np.random`, so this is a re-seed, not a
  refactor.

  > **Update (2026-12-30):** per-pixel seeds are not enough on their own:
  > `lost_mass_option: 1` estimates the mass-loss ratio in whichever pixel
  > runs first. Compute it once per population with a fixed seed before any
  > pixel runs (review, recommendation 6).

### 5. Extinction for the whole sky

The current defaults (`Surot`) cover only the bulge, so the boundary assert
fails off the bulge. We need a map that covers the whole sky:

- `galaxia_3d` (Schlegel et al. 1998 2-D map with a 3-D dust disk): should
  cover the whole sky (to be checked in Phase 0). **This is the likely first
  choice.**
- `gums`: coverage not yet checked.
- `maps_from_dustmaps`: depends on the map. SFD and Planck cover the whole
  sky (2-D). Bayestar covers only dec > -30°, and Marshall only the inner
  plane.
- A hybrid (for example Surot in the bulge, galaxia_3d elsewhere) is a later
  option, following the existing `hybrid_*` modules.

> **Update (2026-12-30):** maps that integrate along one sightline per field
> (Lallement, GUMS with `per_sightline=True`) give every star in a pixel the
> same extinction. Require per-star extinction in HEALPix mode, or use
> `galaxia_3d` (review, recommendation 5).

## Performance

In the decimated regime, **fixed costs per field dominate** and the per-star
cost is small. The plan therefore starts by measuring them.

Fixed costs to measure, for each population and each pixel:

1. Density-grid build and adaptive refinement. The number of grid points
   grows with pixel radius ÷ `grid_resolution`. At the 10 pc default, an
   nside=8 pixel (radius ≈ 7.5°, about 1 kpc in radius at 8 kpc) needs on the
   order of 100² angular points × thousands of distance points, for each of
   the 12 Huston2026 populations. That is likely the largest cost.
2. Extinction boundary check and map lookups.
3. `estimate_average_mass_correction`. Under `lost_mass_option: 1` it is
   cached after the first field, which is good. `lost_mass_option: 2`
   recomputes it with `N_av_mass` (50,000) stars per field.
4. SPISEA isochrone generation for each age and metallicity bin
   ([spisea_generator.py:324](../../synthpop/spisea_generator.py#L324)).
   Check whether SPISEA's disk cache is hit across pixels.
5. Writing output files.

Planned levers:

- Expose `grid_resolution` as a global config setting. Today it is only a
  per-population `PopulationDensity` keyword, and its initial value is
  clamped to at least 10 pc. Scale it with pixel size in decimated runs
  (e.g. 50–200 pc).

  > **Update (2026-12-30):** at 50 pc the mass error in a pixel near the plane
  > grows to +200% for `thin_disk_1`. Set angular and distance resolution
  > separately, and keep distance steps at 50 pc or finer toward the poles.
  > Measured cost at 10 pc: 10 s and 3.2 GB for one population in one nside=8
  > pixel.
- Skip a population in a pixel when a coarse pre-integral of its mass is
  ≪ `scale_factor` × mean mass. Examples are the NSC, NSD and bulge at high
  latitude.
- Run in parallel over pixels, with a `multiprocessing` pool inside one run
  or pixel subsets as cluster array jobs. The seeding scheme above makes the
  two equivalent.

## Review: HEALPix impact on SynthPop's numerical integrals

*Added 2026-12-30, Jessica Lu.*

For a detailed description of how these integrals are implemented today,
and how each would change for HEALPix, see
[healpix_integrals.md](healpix_integrals.md).

HEALPix mainly affects one integral: the mass of each population in the field,
which sets how many stars are drawn. With the masked polar grid in the current
plan, most tested errors were 0.1–1% per pixel, but one thin-disk pixel near
the plane was off by 22%. It can also miss the nuclear star cluster entirely.
Integrating over nested HEALPix sub-pixels avoids the pixel-edge error, but
the Galactic Center still needs adaptive refinement.

### Which integrals are affected

| Integral | Where | Effect of HEALPix |
|---|---|---|
| Mass in the field, ∫ρ d² dΩ dd | `_population_density.py`, `update_location` | **High.** Sets the star count. Needs a new angular scheme. |
| Position sampling (inverts the same integral) | `draw_random_positions` | **High.** Inherits every error in the mass grid. |
| Extinction along the sightline | `lallement2019.py`, `lallement2022.py`, `gums.py` | **High** with those maps. By default, one sightline serves the whole field. |
| Evolved-to-initial mass ratio | `estimate_average_mass_correction` | **Medium.** Depends on which pixel runs first. |
| Initial mass function, velocity distributions | `initial_mass_function/`, `kinematics/` | **None.** They depend on mass or position, not on field shape. |

`center_cone` mode leaves the integration code unchanged, because each cone
is an ordinary small circle. Its problem is scaling the cone up to the pixel.
For nside=8 pixels near the plane, that scaling gives about 10 times too much
mass for `thin_disk_1` and 2 times too much for `thin_disk_7`. In the pixel
centered at b = −4.8° it gives 71% too little for `thin_disk_7`.

### Mass in a pixel

The plan puts a circular grid around each pixel and zeroes the nodes outside
it. The trapezoid rule then sees a jagged edge. The alternative splits each
pixel into nested HEALPix sub-pixels, which have equal area and tile the
pixel exactly, and evaluates one distance integral per sub-pixel.

Error in population mass, relative to a reference with 16,384 sub-pixels:

| nside | Pixel center (l, b) | Population | Masked grid, 10 pc | 1,024 sub-pixels |
|---:|---|---|---:|---:|
| 8 | 0°, −4.8° | thin_disk_1 | +22% | −3.8% |
| 8 | 0°, −4.8° | thin_disk_7 | +0.51% | −0.08% |
| 8 | 0°, −4.8° | bulge | +0.42% | +0.002% |
| 8 | 5.6°, 0° | thin_disk_1 | −0.64% | +0.19% |
| 16 | 2.8°, −4.8° | thin_disk_1 | +0.76% | −0.03% |
| 16 | 2.8°, −4.8° | thin_disk_7 | +0.80% | −0.03% |
| 16 | 2.8°, −4.8° | bulge | +0.48% | −0.005% |

The masked grid used 6,561–6,724 angular nodes at nside=8 and 2,050 at
nside=16, so sub-pixels were more accurate with fewer evaluations.

- **Coarser grids:** the plan suggests 50–200 pc for speed. At 50 pc the
  (0°, −4.8°) errors grow to +200% for `thin_disk_1`, +9.5% for
  `thin_disk_7` and +4.8% for the bulge.
- **Small pixels:** the code never uses fewer than 50 × 25 angular nodes. At
  nside=32 and 64 that minimum sets the grid, and a constant density shows
  about 1% scatter per pixel at any resolution from 10 to 200 pc.
- **Distance steps:** these matter much less. A 50 pc step changed the mass
  by less than 0.001% in most pixels. The exception is `thin_disk_1` toward
  the pole, off by 0.6% at 50 pc, 15% at 100 pc and 77% at 200 pc.

### The Galactic Center

At nside 4 through 64, (l, b) = (0°, 0°) is a corner shared by four pixels.
The model's nuclear star cluster (NSC) sits 0.07° from that corner, and its
mass splits 53% / 47% between two pixels. It is only about 0.1° across, so it
always falls at a pixel edge, far from the grid center.

- **NSC with the masked grid:** at nside 8 and 16, three of the four pixels
  return zero mass and the fourth crashes with an `IndexError`. One of the
  zero-mass pixels should hold 53% of the cluster.
- **This already happens without HEALPix:** a circle of radius 2.8° centered
  at l = 2° contains the whole NSC but returns zero mass. A circle of radius
  1.5° at l = 1° crashes. Fields centered on the Galactic Center are correct
  to 0.1%.
- **Cause of the crash:**
  [_population_density.py:265](../../synthpop/modules/population_density/_population_density.py#L265)
  clips to `len(...)`, while the matching lines elsewhere clip to
  `len(...) - 1`.
- **Nuclear stellar disk (NSD):** the masked grid summed over the four pixels
  is 0.7% low at nside=8 and 2.1% high at nside=16. With 1,024 sub-pixels per
  pixel the error is below 0.1%.
- **Sub-pixels alone do not fix the NSC:** 1,024 per pixel miss all of it at
  nside=8 and 54% at nside=16. Repeatedly splitting only the sub-pixels near
  the center recovers it to 1.3%. That last 1.3% did not shrink with finer
  settings, and its cause is still unknown.

### Other effects

- **Extinction:** the Lallement and GUMS maps default to
  `per_sightline=True`, which integrates dust along the mean (l, b) of all
  stars. In a smooth toy dust disk at nside=16, l ≈ 30°, b ≈ 0°, true A0 at
  3 kpc spans 2.9–4.4 mag, but every star gets 4.5. Averaging l also fails
  where a pixel crosses l = 0° if longitudes run 0–360°, as the plan
  proposes. `galaxia_3d` looks up each star separately, so it avoids both
  problems.
- **Mass-loss correction:** `lost_mass_option: 1` computes the ratio in the
  first field and reuses it. Splitting pixels across jobs would give each job
  its own random estimate. Per-pixel seeds alone therefore do not make runs
  reproducible, as the plan assumes.
- **Circle volume element:** the code weights by sin(r) but places points as
  (Δl, Δb) offsets, which are not quite the same geometry. The total is off
  by 0.07% at 7.5° and 0.3% at 14.6°.
- **Box volume element:**
  [_population_density.py:387](../../synthpop/modules/population_density/_population_density.py#L387)
  converts to radians twice, so its cosine is effectively 1. That is nearly
  right for small boxes, and 0.3% off at 14.7°. The correct factor is
  cos(Δb), measured from the field center. Removing only the extra conversion
  would leave cos(b) and halve the mass at b = 60°.
- **Cost:** one population in one nside=8 pixel at 10 pc took 10 s and
  3.2 GB. That is roughly a day for 768 pixels × 12 populations run one at a
  time. The code also builds the same grid twice, because the direction
  spacing never meets the requested resolution.
- **Star counts for number densities:** `get_n_star_expected`
  ([population.py:650](../../synthpop/population.py#L650)) sets the count,
  then overwrites it by dividing by the average mass. This affects `gums_bar`
  and `besancon2003_bulge` today, and would carry into the per-pixel expected
  counts.

### Recommended changes to the plan

1. Fix the existing problems first: the line 265 crash, the missed
   off-center NSC, the box cosine and the number star count.
2. In `pixel` mode, replace the masked polar grid with nested sub-pixels. To
   draw a star, pick a sub-pixel by mass, then a distance, then a uniform
   position inside it. No stars need rejecting.
3. Split sub-pixels further where the mass has not converged, and always
   around the Galactic Center. Thin disks near the plane need this too.
4. Set angular and distance resolution separately. Keep distance steps at
   50 pc or finer toward the poles.
5. Require per-star extinction in HEALPix mode, or use `galaxia_3d`.
6. Compute the mass-loss ratio once per population with a fixed seed, before
   any pixel runs.
7. Add two tests: the four Galactic Center pixels must sum to the full NSC
   and NSD mass, and `thin_disk_1` must converge at |b| < 5°. The planned
   constant-density test would miss both failures.

### How this was tested

Tests used the `healpix` branch at commit `0547640`, calling the real density
classes and `update_location` with a pixel mask added from outside. No
repository code was changed. The 10 pc masked-grid errors used the plan's
angular grid with 50 pc distance steps.

Not tested: a full SynthPop run with stars and isochrones, real extinction
maps (the dust result is a toy model), and drawing stars from sub-pixels. The
all-sky cost is extrapolated from one pixel.

## Phases

### Phase 0: profile and decide (no code changes to the core)

- Time one field at three sightlines, each matching an nside=8 and an
  nside=16 pixel: the Galactic center region, the anticenter plane, and a
  Galactic pole. Use Huston2026, the `galaxia_3d` extinction map and
  `scale_factor` ∈ {1e3, 1e5}. Split the time into the costs listed in
  Performance.
- Estimate the all-sky star count from the summed `total_mass` per
  population, and choose a `scale_factor` that gives about 10⁵–10⁶ output
  stars.
- Choose the extinction map that covers the whole sky.
- Write the results in `docs/dev/healpix_profiling.md`.

### Phase 1: `center_cone` mode, end to end

- HEALPix location generator, config keys, `hpix` plumbing, filename keys,
  per-pixel seeds.
- `hpix` and `weight` columns, the per-pixel summary table, and combined
  output.
- **Acceptance:** an all-sky run at nside=8 finishes. A
  `healpy.mollview` of the expected and generated counts looks reasonable.
  Re-running a subset of pixels reproduces the same stars.

### Phase 2: `pixel` mode

- `healpix` field shape in `PopulationDensity`: bounding grid, mask, drawing
  with rejection, boundary check for extinction.
- **Acceptance:** all tests in Validation pass.

### Phase 3: speed

- Global `grid_resolution`, skipping negligible populations, parallel
  execution.
- **Acceptance:** an all-sky nside=16 run fits a time budget agreed after
  Phase 0. Target: under 1 hour on a laptop.

### Phase 4: docs and tutorial

- Section in `docs/source/configuration.rst`, an example config
  `config_files/allsky_healpix.synthpop_conf`, and a short notebook that makes
  an all-sky map from the summary table.

## Validation and tests

New tests go in `synthpop/tests/test_healpix.py` (pytest, `py314` env):

1. **Location generator:** gives the right number of pixels and their centers,
   both for a subset and for all pixels, in RING and NEST ordering.
2. **Masked-grid mass:** for a `constant` density, the pixel `total_mass`
   matches the density × the volume of the pixel cone to within a stated
   tolerance, for nside 4, 8 and 16. This tests the edge-mask error directly.
3. **Mass conservation:** for a smooth model, the sum of `total_mass` over all
   pixels at nside=8 matches the sum at nside=16 to within a stated
   tolerance.
4. **Membership:** every drawn star has `ang2pix(l, b) == hpix`. This
   includes pixels at the poles and pixels that straddle `l = 0`.
5. **Agreement with existing fields:** a small `circle` field at the center
   of a large pixel and the same pixel in `pixel` mode give the same surface
   density near the center, within Poisson noise.
6. **Reproducibility:** splitting pixels across two runs gives the same
   stars as one run.
7. **Galactic Center** (added from the review): the four pixels that meet at
   (0°, 0°) sum to the full NSC and NSD mass.
8. **Thin disk near the plane** (added from the review): the `thin_disk_1`
   mass converges in pixels at |b| < 5°.

## Files likely to change

- [synthpop/synthpop_utils/synthpop_control.py](../../synthpop/synthpop_utils/synthpop_control.py):
  config keys and the location generator.
- [synthpop/synthpop_main.py](../../synthpop/synthpop_main.py): pixel
  plumbing, filenames, seeds, combined output.
- [synthpop/population.py](../../synthpop/population.py): `set_position`,
  the extinction boundary check, the weight column.
- [synthpop/modules/population_density/_population_density.py](../../synthpop/modules/population_density/_population_density.py):
  the `healpix` field shape, mask, drawing with rejection, global
  `grid_resolution`.
- [synthpop/synthpop_utils/synthpop_logging.py](../../synthpop/synthpop_utils/synthpop_logging.py):
  `update_location` logging for the HEALPix case.
- [synthpop/config_files/_default.synthpop_conf](../../synthpop/config_files/_default.synthpop_conf):
  new keys with defaults that turn HEALPix mode off.
- New: `synthpop/synthpop_utils/healpix_utils.py`,
  `synthpop/tests/test_healpix.py`.

## Open questions

1. **Which decimation is wanted:** `center_cone`, `pixel`, or both? The plan
   assumes both, with `pixel` as the default for science.
2. **Frame:** are HEALPix pixels in Galactic coordinates enough, or are
   equatorial pixels needed (for example for Roman or Rubin footprints)?
3. **Target:** which nside, how many output stars, and what wall-clock time
   counts as "fast"?
4. **Model and extinction:** Huston2026 with SPISEA plus galaxia_3d, or
   something else?
5. **Output:** one combined parquet file, or per-pixel files, or both?
6. **Upstream:** is this meant to go back to the main SynthPop repository? If
   so, check the design with the maintainers before Phase 2.
