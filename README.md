# Galactic Plane Mapping

This project uses a local high-quality Gaia DR3 sample to map nearby stars in Galactic coordinates and visualize the structure of the local Galactic disk.

## Research Question

Can a clean nearby Gaia DR3 sample reveal the flattened structure of the local Galactic plane within a few hundred parsecs of the Sun?

## Gaia DR3 Selection Criteria

The script queries `gaiadr3.gaia_source` with these quality and scope filters:

- `parallax_over_error > 20` for high signal-to-noise parallaxes
- `parallax > 2` and `parallax < 100`, corresponding roughly to 10-500 pc before final filtering
- `phot_g_mean_mag < 15`
- non-null `phot_g_mean_mag` and `bp_rp`
- `ruwe < 1.4` to reduce problematic astrometric solutions
- `visibility_periods_used >= 8`
- ordered by `random_index` for a reproducible sample

The default run queries the top 75,000 matching sources, then applies a final Sun-centered distance filter of 5-500 pc.

## How to Run

Install dependencies if needed:

```powershell
python -m pip install astropy astroquery plotly matplotlib pandas numpy
```

Run with defaults:

```powershell
python Galactic_Plane_Mapping.py
```

Run with explicit project settings:

```powershell
python Galactic_Plane_Mapping.py --top 75000 --max-distance 500 --z-cut 150
```

The raw Gaia query is cached to `gaia_local_sample.csv`, so later runs do not re-query Gaia unless you pass:

```powershell
python Galactic_Plane_Mapping.py --refresh-cache
```

## Outputs

- `gaia_local_sample.csv`: cached raw Gaia query result
- `gaia_local_cleaned.csv`: cleaned sample with distances, Galactic coordinates, Galactocentric positions, and parallax-error diagnostics
- `Plots/gaia_3d_local_disk.html`: interactive 3D Plotly map
- `Plots/top_view_galactic_plane_density.png`: top-down disk density map with the Sun marked
- `Plots/side_view_disk_thickness.png`: side-view density map with the `|Z|` disk cut marked
- `Plots/sky_distribution_galactic_coordinates.png`: sky distribution in Galactic longitude and latitude
- `Plots/distance_distribution.png`: distance histogram
- `Plots/galactic_latitude_distribution.png`: Galactic latitude histogram
- `Plots/gaia_color_magnitude_diagram.png`: Hertzsprung-Russell style color-magnitude diagram

## Validation Metrics

The script prints summary checks for the cleaned sample:

- number of stars retained
- distance range, mean, median, and maximum distance
- median relative parallax error, using `parallax_error / parallax`
- spatial spread in Galactocentric X, Y, and Z
- full-sample and disk-focused flatness ratios, computed as vertical spread divided by average in-plane spread

A lower disk flatness ratio indicates a more flattened structure, which is expected for a disk-focused Galactic-plane sample.

## Limitations

- The sample is local, with the default analysis limited to within 500 pc of the Sun.
- The Gaia magnitude cut biases the sample toward brighter stars.
- The script uses simple inverse-parallax distances. This is reasonable here because the sample requires high parallax signal-to-noise, but it is not suitable for all Gaia analyses.
