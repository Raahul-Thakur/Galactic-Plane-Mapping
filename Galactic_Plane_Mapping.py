"""Map the local Galactic plane using a clean Gaia DR3 sample."""

from argparse import ArgumentParser
from pathlib import Path

import astropy.units as u
from astropy.coordinates import Galactocentric, SkyCoord
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import plotly.graph_objects as go


def build_query(top):
    """Build the Gaia DR3 ADQL query for a high-quality local sample."""
    return f"""
SELECT TOP {top}
    source_id,
    ra,
    dec,
    parallax,
    parallax_error,
    parallax_over_error,
    phot_g_mean_mag,
    bp_rp,
    ruwe,
    visibility_periods_used,
    random_index
FROM gaiadr3.gaia_source
WHERE parallax_over_error > 20
  AND parallax > 2
  AND parallax < 100
  AND phot_g_mean_mag < 15
  AND phot_g_mean_mag IS NOT NULL
  AND bp_rp IS NOT NULL
  AND ruwe < 1.4
  AND visibility_periods_used >= 8
ORDER BY random_index
"""


def fetch_gaia_data(top, cache_path, refresh_cache=False):
    """Load Gaia data from cache when available, otherwise query Gaia DR3."""
    if cache_path.exists() and not refresh_cache:
        print(f"Loading cached Gaia sample from {cache_path}")
        return pd.read_csv(cache_path)

    from astroquery.gaia import Gaia

    Gaia.TIMEOUT = 300
    print(f"Querying Gaia DR3 for TOP {top} sources...")
    job = Gaia.launch_job_async(build_query(top))
    result = job.get_results()
    df = result.to_pandas()
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(cache_path, index=False)
    print(f"Retrieved {len(df)} high-quality stars from Gaia DR3.")
    print(f"Cached raw Gaia sample to {cache_path}")
    return df


def clean_data(df, max_distance):
    """Clean Gaia rows and derive local distance and absolute magnitude."""
    df = df.replace([np.inf, -np.inf], np.nan).dropna(
        subset=[
            "ra",
            "dec",
            "parallax",
            "parallax_error",
            "parallax_over_error",
            "phot_g_mean_mag",
            "bp_rp",
        ]
    )

    df = df[df["parallax"] > 0].copy()
    df["distance_pc"] = 1000.0 / df["parallax"]
    df = df[(df["distance_pc"] > 5) & (df["distance_pc"] < max_distance)].copy()
    df["abs_g_mag"] = df["phot_g_mean_mag"] - 5 * np.log10(df["distance_pc"] / 10)
    df["relative_parallax_error"] = df["parallax_error"] / df["parallax"]

    print(f"Stars after final distance filtering: {len(df)}")
    return df


def add_coordinates(df):
    """Add Galactic sky coordinates and Galactocentric Cartesian positions."""
    coords = SkyCoord(
        ra=df["ra"].values * u.deg,
        dec=df["dec"].values * u.deg,
        distance=df["distance_pc"].values * u.pc,
        frame="icrs",
    )

    gal = coords.galactic
    df["l_deg"] = gal.l.degree
    df["b_deg"] = gal.b.degree

    gc = coords.transform_to(Galactocentric())
    df["gal_x"] = gc.x.to(u.pc).value
    df["gal_y"] = gc.y.to(u.pc).value
    df["gal_z"] = gc.z.to(u.pc).value
    df["r_sun"] = df["distance_pc"]

    return df


def print_validation_metrics(df, df_disk, z_cut):
    """Print compact science checks for the full and disk-focused samples."""
    print("\n===== VALIDATION METRICS: FULL LOCAL SAMPLE =====")
    print(f"Number of stars: {len(df)}")
    print(f"Distance range: {df['distance_pc'].min():.2f} pc to {df['distance_pc'].max():.2f} pc")
    print(f"Mean distance: {df['distance_pc'].mean():.2f} pc")
    print(f"Median distance: {df['distance_pc'].median():.2f} pc")
    print(f"Max distance from Sun: {df['r_sun'].max():.2f} pc")
    print(f"Median relative parallax error: {df['relative_parallax_error'].median():.4f}")

    print("\nSpatial spread, Galactocentric frame:")
    print(f"Std X: {df['gal_x'].std():.2f} pc")
    print(f"Std Y: {df['gal_y'].std():.2f} pc")
    print(f"Std Z: {df['gal_z'].std():.2f} pc")
    print(f"Z range: {df['gal_z'].min():.2f} pc to {df['gal_z'].max():.2f} pc")

    full_flatness = df["gal_z"].std() / (
        (df["gal_x"].std() + df["gal_y"].std()) / 2
    )
    print(f"Full sample flatness ratio Z / XY: {full_flatness:.3f}")

    print("\n===== VALIDATION METRICS: DISK-FOCUSED SAMPLE =====")
    print(f"Disk sample stars |Z| < {z_cut} pc: {len(df_disk)}")

    disk_flatness = df_disk["gal_z"].std() / (
        (df_disk["gal_x"].std() + df_disk["gal_y"].std()) / 2
    )
    print(f"Disk flatness ratio Z / XY: {disk_flatness:.3f}")

    if disk_flatness < 0.45:
        print("Validation: disk-focused sample is reasonably flattened.")
    else:
        print("Validation warning: disk sample still appears vertically thick.")


def save_matplotlib_plot(path, show_plots):
    """Save the active Matplotlib figure, optionally display it, then close it."""
    plt.tight_layout()
    plt.savefig(path, dpi=200)
    print(f"Saved {path}")
    if show_plots:
        plt.show()
    plt.close()


def get_sun_galactocentric_xy():
    """Return the Sun's X/Y position in Astropy's default Galactocentric frame."""
    sun = SkyCoord(l=0 * u.deg, b=0 * u.deg, distance=0 * u.pc, frame="galactic")
    sun_gc = sun.transform_to(Galactocentric())
    return sun_gc.x.to(u.pc).value, sun_gc.y.to(u.pc).value


def make_plots(df, df_disk, plots_dir, z_cut, show_plots=False):
    """Create the interactive 3D map and static diagnostic plots."""
    plots_dir.mkdir(parents=True, exist_ok=True)

    plot_df = df_disk.sample(min(len(df_disk), 25000), random_state=42)

    fig = go.Figure(
        data=[
            go.Scatter3d(
                x=plot_df["gal_x"],
                y=plot_df["gal_y"],
                z=plot_df["gal_z"],
                mode="markers",
                marker=dict(
                    size=2,
                    color=plot_df["bp_rp"],
                    colorscale="Plasma",
                    colorbar=dict(title="BP - RP color"),
                    opacity=0.65,
                ),
                text=[
                    f"Distance: {d:.1f} pc<br>G: {g:.2f}<br>BP-RP: {c:.2f}"
                    for d, g, c in zip(
                        plot_df["distance_pc"],
                        plot_df["phot_g_mean_mag"],
                        plot_df["bp_rp"],
                    )
                ],
                hoverinfo="text",
            )
        ]
    )
    fig.update_layout(
        title=f"Gaia DR3 Disk-Focused Local Stellar Distribution |Z| < {z_cut} pc",
        scene=dict(
            xaxis_title="Galactocentric X (pc)",
            yaxis_title="Galactocentric Y (pc)",
            zaxis_title="Galactocentric Z (pc)",
            aspectmode="data",
        ),
        height=850,
        width=900,
    )
    html_path = plots_dir / "gaia_3d_local_disk.html"
    fig.write_html(html_path)
    print(f"Saved {html_path}")
    if show_plots:
        fig.show()

    plt.figure(figsize=(8, 8))
    plt.hexbin(df_disk["gal_x"], df_disk["gal_y"], gridsize=80, bins="log", mincnt=1)
    sun_x, sun_y = get_sun_galactocentric_xy()
    plt.scatter([sun_x], [sun_y], c="red", s=70, marker="*", edgecolors="black", label="Sun")
    plt.xlabel("Galactocentric X (pc)")
    plt.ylabel("Galactocentric Y (pc)")
    plt.title("Top View: Disk-Focused Local Galactic Plane Density")
    plt.colorbar(label="log10(star count)")
    plt.legend(loc="best")
    plt.axis("equal")
    save_matplotlib_plot(plots_dir / "top_view_galactic_plane_density.png", show_plots)

    plt.figure(figsize=(8, 5))
    plt.hexbin(df["gal_x"], df["gal_z"], gridsize=80, bins="log", mincnt=1)
    plt.axhline(z_cut, color="red", linestyle="--", linewidth=1.2, label=f"+{z_cut} pc")
    plt.axhline(-z_cut, color="red", linestyle="--", linewidth=1.2, label=f"-{z_cut} pc")
    plt.xlabel("Galactocentric X (pc)")
    plt.ylabel("Galactocentric Z (pc)")
    plt.title(f"Side View: Local Galactic Disk Thickness |Z| < {z_cut} pc")
    plt.colorbar(label="log10(star count)")
    plt.legend(loc="best")
    plt.axis("equal")
    save_matplotlib_plot(plots_dir / "side_view_disk_thickness.png", show_plots)

    plt.figure(figsize=(10, 5))
    plt.scatter(df["l_deg"], df["b_deg"], s=1, alpha=0.35)
    plt.xlabel("Galactic Longitude l (degrees)")
    plt.ylabel("Galactic Latitude b (degrees)")
    plt.title("Sky Distribution in Galactic Coordinates")
    plt.xlim(0, 360)
    plt.ylim(-90, 90)
    save_matplotlib_plot(plots_dir / "sky_distribution_galactic_coordinates.png", show_plots)

    plt.figure(figsize=(8, 5))
    plt.hist(df["distance_pc"], bins=60)
    plt.xlabel("Distance from Sun (pc)")
    plt.ylabel("Number of Stars")
    plt.title("Distance Distribution of Gaia DR3 Local Sample")
    save_matplotlib_plot(plots_dir / "distance_distribution.png", show_plots)

    plt.figure(figsize=(8, 5))
    plt.hist(df["b_deg"], bins=60)
    plt.xlabel("Galactic Latitude b (degrees)")
    plt.ylabel("Number of Stars")
    plt.title("Galactic Latitude Distribution")
    save_matplotlib_plot(plots_dir / "galactic_latitude_distribution.png", show_plots)

    plt.figure(figsize=(7, 8))
    plt.scatter(df["bp_rp"], df["abs_g_mag"], s=1, alpha=0.35)
    plt.gca().invert_yaxis()
    plt.xlabel("BP - RP Color")
    plt.ylabel("Absolute G Magnitude")
    plt.title("Gaia Color-Magnitude Diagram")
    save_matplotlib_plot(plots_dir / "gaia_color_magnitude_diagram.png", show_plots)


def parse_args():
    parser = ArgumentParser(
        description="Map a local Gaia DR3 sample in Galactic coordinates."
    )
    parser.add_argument("--top", type=int, default=75000, help="Number of Gaia rows to query.")
    parser.add_argument(
        "--max-distance",
        type=float,
        default=500.0,
        help="Maximum Sun-centered distance in parsecs.",
    )
    parser.add_argument(
        "--z-cut",
        type=float,
        default=150.0,
        help="Disk-focused vertical cut in parsecs.",
    )
    parser.add_argument(
        "--cache",
        type=Path,
        default=Path("gaia_local_sample.csv"),
        help="CSV cache for the raw Gaia query result.",
    )
    parser.add_argument(
        "--cleaned-output",
        type=Path,
        default=Path("gaia_local_cleaned.csv"),
        help="CSV output for the cleaned and coordinate-augmented sample.",
    )
    parser.add_argument(
        "--plots-dir",
        type=Path,
        default=Path("Plots"),
        help="Directory where plots will be saved.",
    )
    parser.add_argument(
        "--refresh-cache",
        action="store_true",
        help="Force a new Gaia query even if the cache exists.",
    )
    parser.add_argument(
        "--show-plots",
        action="store_true",
        help="Display plots interactively after saving them.",
    )
    return parser.parse_args()


def main():
    args = parse_args()

    try:
        raw_df = fetch_gaia_data(args.top, args.cache, args.refresh_cache)
    except Exception as e:
        print("Gaia query failed:", e)
        return

    if raw_df.empty:
        print("No Gaia data available.")
        return

    df = clean_data(raw_df, args.max_distance)
    if df.empty:
        print("No stars remain after cleaning and distance filtering.")
        return

    df = add_coordinates(df)
    df_disk = df[np.abs(df["gal_z"]) < args.z_cut].copy()

    args.cleaned_output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.cleaned_output, index=False)
    print(f"Saved cleaned dataset to {args.cleaned_output}")

    print_validation_metrics(df, df_disk, args.z_cut)
    make_plots(df, df_disk, args.plots_dir, args.z_cut, args.show_plots)


if __name__ == "__main__":
    main()
