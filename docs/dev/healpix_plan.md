# HEALPix support: plan

- **Branch:** `healpix` (from `version2` @ `13e4c57`)
- **Status:** Draft. Nothing is implemented yet.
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
- Skip a population in a pixel when a coarse pre-integral of its mass is
  ≪ `scale_factor` × mean mass. Examples are the NSC, NSD and bulge at high
  latitude.
- Run in parallel over pixels, with a `multiprocessing` pool inside one run
  or pixel subsets as cluster array jobs. The seeding scheme above makes the
  two equivalent.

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
