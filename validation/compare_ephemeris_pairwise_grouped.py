#!/usr/bin/env python3
"""Compare a 13-body simulation against JPL Horizons in Cartesian and sky coordinates.

In addition to the existing Cartesian state errors and geocentric geometric
right ascension/declination in FK5 J2000.0, this script compares all ordered
inter-body distances (for example, Earth–Moon separation). The geocentric direction is formed by subtracting Earth's position
from each target's position at the same coordinate epoch. It does NOT include
light-time, stellar aberration, precession/nutation of date, or a topocentric
observer location; these are geometric geocentric directions, not apparent
observed coordinates.

Expected files in the same directory (or pass --data):
    constants.py  : defines P0 (days)
    combined.npy  : shape (number_of_entries, 77) or (number_of_entries, 78)

Each combined.npy row contains 12 integrated-body states followed by the
Sun's three positions. The 77-column layout omits the final unused Sun-vz
slot; it is padded internally to the 78-column [x, vx, y, vy, z, vz] layout.
Positions are in AU. By default, velocities are interpreted as AU per P0
(simulation time unit) and divided by P0 to obtain AU/day. Use
--velocity-unit au/day if the stored values are already AU/day.

The initial conditions are assumed to be at --initial-epoch. The first saved
row is one integration step later, because GE13Raccurated starts by integrating
from t=0 to t=P0/3000 before writing its first row.

Horizons vectors are queried in the ICRF-aligned equatorial reference plane
and transformed to FK5, J2000.0 before comparison. Geocentric RA/Dec are then
calculated from target-minus-Earth position vectors in that frame.

Example:
    python compare_ephemeris_radec.py 2024-01-01T00:00:00 2025-01-01T00:00:00

Additional outputs:
    <output>_pair_distances.csv       Per-time, per-directed-pair separations and errors
    <output>_pair_distance_error.png  13-panel heatmap: each panel groups one body's
                                      distances to all 12 other bodies. All panels
                                      share one global logarithmic color scale.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import astropy.units as u
from astropy.time import Time, TimeDelta
from astropy.coordinates import (
    CartesianDifferential,
    CartesianRepresentation,
    FK5,
    ICRS,
    SkyCoord,
)
from astroquery.jplhorizons import Horizons

from constants import P0


# ---------------------------------------------------------------------------
# Simulation layout and comparison conventions
# ---------------------------------------------------------------------------

BODIES = [
    # name, Horizons target ID, id_type (None for major bodies)
    ("Mercury", "199", None),
    ("Venus", "299", None),
    ("Earth", "399", None),
    ("Moon", "301", None),
    ("Mars", "499", None),
    ("Jupiter", "599", None),
    ("Saturn", "699", None),
    ("Uranus", "799", None),
    ("Neptune", "899", None),
    ("Ceres", "1", "smallbody"),
    ("Vesta", "4", "smallbody"),
    ("Pallas", "2", "smallbody"),
    ("Sun", "10", None),
]

N_BODIES = len(BODIES)
N_VALUES_PER_BODY = 6
N_COLUMNS = N_BODIES * N_VALUES_PER_BODY

# P0 in constants.py is in days. The stored interval is P0/3000 days.
SAMPLES_PER_P0 = 3000
SECONDS_PER_DAY = 86400.0
SAMPLE_DT_TCB = float(P0) * SECONDS_PER_DAY / SAMPLES_PER_P0

# Unix epoch is the same physical instant represented in TCB.
TCB_EPOCH = Time(0.0, format="unix", scale="utc").tcb
FK5_J2000 = FK5(equinox=Time(2000.0, format="jyear", scale="tt"))

# IAU TCB/TDB scaling constant. For TCB-compatible BCRS coordinates,
# x_TDB = (1 - LB) * x_TCB. Therefore convert Horizons' TDB-compatible
# positions to TCB-compatible positions by dividing by (1 - LB).
LB = 1.550519768e-8
TCB_TDB_LENGTH_FACTOR = 1.0 - LB

AU_KM = u.au.to(u.km)
AU_M = u.au.to(u.m)


def parse_utc(value: str) -> Time:
    """Parse an ISO timestamp that is explicitly interpreted as UTC."""
    try:
        return Time(value, format="isot", scale="utc")
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            f"Invalid ISO timestamp {value!r}; use YYYY-MM-DDTHH:MM:SS"
        ) from exc


def transform_icrs_to_fk5_j2000(
    positions: np.ndarray,
    velocities: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Transform ICRS Cartesian states to FK5 J2000, including velocities.

    Both inputs must have shape (..., 3), with positions in AU and velocities
    in AU/day. Attaching a CartesianDifferential ensures the frame transform
    is applied consistently to the velocity vectors as well as positions.
    """
    positions = np.asarray(positions, dtype=float)
    velocities = np.asarray(velocities, dtype=float)
    if positions.shape != velocities.shape or positions.shape[-1] != 3:
        raise ValueError(
            "positions and velocities must have identical (..., 3) shapes; "
            f"got {positions.shape} and {velocities.shape}"
        )

    rep = CartesianRepresentation(
        positions[..., 0] * u.au,
        positions[..., 1] * u.au,
        positions[..., 2] * u.au,
        differentials=CartesianDifferential(
            velocities[..., 0] * u.au / u.day,
            velocities[..., 1] * u.au / u.day,
            velocities[..., 2] * u.au / u.day,
        ),
    )
    transformed = SkyCoord(rep, frame=ICRS()).transform_to(FK5_J2000)
    new_pos = np.moveaxis(transformed.cartesian.xyz.to_value(u.au), 0, -1)
    new_vel = np.moveaxis(
        transformed.cartesian.differentials["s"].d_xyz.to_value(u.au / u.day),
        0,
        -1,
    )
    return new_pos, new_vel


def cartesian_to_radec(geocentric_positions: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Convert (..., 3) FK5 Cartesian directions to RA and Dec in degrees.

    The input vectors may have any common distance unit. Zero-length vectors
    (notably Earth relative to itself) produce NaN coordinates.
    """
    xyz = np.asarray(geocentric_positions, dtype=float)
    if xyz.shape[-1] != 3:
        raise ValueError(f"Expected (..., 3) position vectors, got {xyz.shape}")

    x, y, z = np.moveaxis(xyz, -1, 0)
    rho = np.hypot(x, y)
    norm = np.sqrt(x * x + y * y + z * z)
    valid = np.isfinite(norm) & (norm > 0.0)

    ra_deg = np.mod(np.degrees(np.arctan2(y, x)), 360.0)
    dec_deg = np.degrees(np.arctan2(z, rho))
    ra_deg = np.where(valid, ra_deg, np.nan)
    dec_deg = np.where(valid, dec_deg, np.nan)
    return ra_deg, dec_deg


def geocentric_radec_errors(
    r_sim: np.ndarray,
    r_jpl: np.ndarray,
) -> tuple[np.ndarray, ...]:
    """Compute geocentric RA/Dec and angular residuals for all bodies.

    Both input arrays must be in the same coordinate frame and have shape
    (time, body, xyz). The Earth body's own geocentric direction is undefined
    and is returned as NaN.

    Returns RA_sim, Dec_sim, RA_JPL, Dec_JPL (degrees), wrapped Delta-RA
    (degrees), Delta-RA*cos(Dec_JPL) (arcsec), Delta-Dec (arcsec), and the
    great-circle angular separation (arcsec).
    """
    if r_sim.shape != r_jpl.shape or r_sim.ndim != 3 or r_sim.shape[-1] != 3:
        raise ValueError(
            "Simulation and Horizons positions must have matching (time, body, 3) shapes"
        )

    earth_index = next(i for i, body in enumerate(BODIES) if body[0] == "Earth")
    r_sim_geo = r_sim - r_sim[:, earth_index:earth_index + 1, :]
    r_jpl_geo = r_jpl - r_jpl[:, earth_index:earth_index + 1, :]

    ra_sim, dec_sim = cartesian_to_radec(r_sim_geo)
    ra_jpl, dec_jpl = cartesian_to_radec(r_jpl_geo)

    # Wrap into [-180, +180) so a 359.999 -> 0.001 degree crossing is small.
    delta_ra_deg = (ra_sim - ra_jpl + 180.0) % 360.0 - 180.0
    delta_dec_deg = dec_sim - dec_jpl

    # A coordinate RA difference is not itself an angular distance on the sky.
    # Its east-west component is Delta-RA*cos(Dec); use the JPL declination.
    delta_ra_cosdec_arcsec = (
        delta_ra_deg * np.cos(np.deg2rad(dec_jpl)) * 3600.0
    )
    delta_dec_arcsec = delta_dec_deg * 3600.0

    def unit_vectors(vectors: np.ndarray) -> np.ndarray:
        lengths = np.linalg.norm(vectors, axis=-1, keepdims=True)
        return np.divide(
            vectors,
            lengths,
            out=np.full_like(vectors, np.nan, dtype=float),
            where=lengths > 0.0,
        )

    u_sim = unit_vectors(r_sim_geo)
    u_jpl = unit_vectors(r_jpl_geo)
    cross_norm = np.linalg.norm(np.cross(u_sim, u_jpl), axis=-1)
    dot = np.sum(u_sim * u_jpl, axis=-1)
    angular_error_arcsec = np.degrees(np.arctan2(cross_norm, dot)) * 3600.0

    return (
        ra_sim,
        dec_sim,
        ra_jpl,
        dec_jpl,
        delta_ra_deg,
        delta_ra_cosdec_arcsec,
        delta_dec_arcsec,
        angular_error_arcsec,
    )


def tcb_seconds_to_time(tcb_seconds: np.ndarray | float) -> Time:
    """Convert seconds since the Unix epoch, counted in TCB, to Astropy Time."""
    return TCB_EPOCH + TimeDelta(
        np.asarray(tcb_seconds, dtype=float), format="sec", scale="tcb"
    )


def select_simulation_indices(
    data_length: int,
    start_utc: Time,
    end_utc: Time,
    stride: int,
    initial_epoch_tcb: float,
) -> np.ndarray:
    """Select stored rows within the UTC period, using their TCB grid times.

    The selected simulation samples are compared at their exact sample times;
    start/end are therefore rounded inward to the first/last available sample.
    """
    if start_utc >= end_utc:
        raise ValueError("START must be earlier than END")
    if stride < 1:
        raise ValueError("--stride must be at least 1")

    start_tcb = (start_utc.tcb - TCB_EPOCH).to_value("sec")
    end_tcb = (end_utc.tcb - TCB_EPOCH).to_value("sec")

    first_sample_tcb = initial_epoch_tcb + SAMPLE_DT_TCB
    first_float = (start_tcb - first_sample_tcb) / SAMPLE_DT_TCB
    last_float = (end_tcb - first_sample_tcb) / SAMPLE_DT_TCB

    # Small tolerances avoid dropping an endpoint because of floating-point
    # roundoff when it lies exactly on a sample.
    first_idx = max(0, int(np.ceil(first_float - 1e-10)))
    last_idx = min(data_length - 1, int(np.floor(last_float + 1e-10)))

    if first_idx > last_idx:
        data_start = tcb_seconds_to_time(first_sample_tcb).utc.isot
        data_end = tcb_seconds_to_time(
            first_sample_tcb + (data_length - 1) * SAMPLE_DT_TCB
        ).utc.isot
        raise ValueError(
            "The requested interval contains no stored samples. "
            f"Available interval is approximately {data_start} to {data_end} UTC."
        )

    indices = np.arange(first_idx, last_idx + 1, stride, dtype=int)
    # Include the final available sample in the requested interval.
    if indices[-1] != last_idx:
        indices = np.append(indices, last_idx)
    return indices


def unpack_simulation_rows(
    data: np.ndarray,
    indices: np.ndarray,
    velocity_unit: str,
    coordinate_center: str,
) -> tuple[np.ndarray, np.ndarray]:
    """Return simulation positions and velocities with shape (time, body, xyz)."""
    rows = np.asarray(data[indices], dtype=float)
    if rows.ndim != 2 or rows.shape[1] not in (N_COLUMNS - 1, N_COLUMNS):
        raise ValueError(
            f"Expected combined.npy shape (N, {N_COLUMNS - 1}) or "
            f"(N, {N_COLUMNS}); got {data.shape}."
        )
    if rows.shape[1] == N_COLUMNS - 1:
        # The MATLAB output has 77 columns: Sun x, y, z occupy columns
        # 73, 75, 77, with the three velocity slots zero-filled. Append the
        # final missing slot to obtain 13 blocks of six values.
        rows = np.pad(rows, ((0, 0), (0, 1)), mode="constant")

    # For each body the stored order is [x, vx, y, vy, z, vz].
    packed = rows.reshape(len(indices), N_BODIES, N_VALUES_PER_BODY)
    r_sim = packed[:, :, 0::2].copy()  # AU
    v_sim = packed[:, :, 1::2].copy()

    if velocity_unit == "au_per_p0":
        # One simulation time unit corresponds to P0 days.
        v_sim /= float(P0)
    elif velocity_unit == "au_per_day":
        pass
    else:  # defensive; argparse should prevent this
        raise ValueError(f"Unsupported velocity unit: {velocity_unit}")

    if coordinate_center == "sun":
        sun_index = next(i for i, body in enumerate(BODIES) if body[0] == "Sun")
        r_sun = r_sim[:, sun_index:sun_index + 1, :].copy()
        v_sun = v_sim[:, sun_index:sun_index + 1, :].copy()
        r_sim -= r_sun
        v_sim -= v_sun
    elif coordinate_center != "ssb":
        raise ValueError(f"Unsupported coordinate center: {coordinate_center}")

    return r_sim, v_sim


def query_horizons(
    tdb_jd: np.ndarray,
    center: str,
    refplane: str,
    batch_size: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Fetch geometric state vectors for all bodies at the requested TDB epochs.

    Output arrays have shape (n_epochs, 13, 3), in AU and AU/day.
    """
    n_epochs = len(tdb_jd)
    r_jpl = np.empty((n_epochs, N_BODIES, 3), dtype=float)
    v_jpl = np.empty((n_epochs, N_BODIES, 3), dtype=float)

    for body_index, (name, target_id, id_type) in enumerate(BODIES):
        print(f"Querying Horizons: {name} ({target_id})")
        for lo in range(0, n_epochs, batch_size):
            hi = min(lo + batch_size, n_epochs)
            epochs_batch = np.asarray(tdb_jd[lo:hi], dtype=float).tolist()

            query = Horizons(
                id=target_id,
                id_type=id_type,
                location=center,
                epochs=epochs_batch,
            )
            table = query.vectors(
                refplane=refplane,
                aberrations="geometric",
            )

            if len(table) != hi - lo:
                raise RuntimeError(
                    f"Horizons returned {len(table)} rows for {hi - lo} epochs "
                    f"while querying {name}."
                )

            def column_in_unit(column_name: str, unit: u.UnitBase) -> np.ndarray:
                column = table[column_name]
                column_unit = getattr(column, "unit", None)
                values = np.asarray(column, dtype=float)
                if column_unit is None:
                    # Horizons vectors are requested in the default AU/AU-day units.
                    return values
                return (values * column_unit).to_value(unit)

            r_jpl[lo:hi, body_index, :] = np.column_stack([
                column_in_unit("x", u.au),
                column_in_unit("y", u.au),
                column_in_unit("z", u.au),
            ])
            v_jpl[lo:hi, body_index, :] = np.column_stack([
                column_in_unit("vx", u.au / u.day),
                column_in_unit("vy", u.au / u.day),
                column_in_unit("vz", u.au / u.day),
            ])

    # The initial-state frame test selected FK5 J2000.0. Apply the same
    # ICRS -> FK5 transformation to every Horizons state before comparing.
    return transform_icrs_to_fk5_j2000(r_jpl, v_jpl)



# All ordered body pairs: for each reference body, list its distance to every
# other body. Thus A->B and B->A are both present intentionally, so each body's
# complete set of 12 relationships can be inspected together.
BODY_PAIRS = [
    (reference, other)
    for reference in range(N_BODIES)
    for other in range(N_BODIES)
    if other != reference
]
BODY_PAIR_LABELS = [
    f"{BODIES[i][0]}–{BODIES[j][0]}" for i, j in BODY_PAIRS
]


def interbody_distance_errors(
    r_sim: np.ndarray,
    r_jpl: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compare all pairwise separations for simulation and Horizons.

    Parameters
    ----------
    r_sim, r_jpl
        Cartesian positions with shape (time, body, xyz), in the same frame
        and length unit (AU).

    Returns
    -------
    sim_distance_km, jpl_distance_km, abs_error_km, relative_error
        Arrays with shape (time, N_BODIES * (N_BODIES - 1)). The pairs are
        ordered by reference body, with all other bodies listed consecutively.

    A->B and B->A intentionally appear separately (with equal distance
    errors), allowing all distances from a given reference body to be grouped.
    Pairwise distances are invariant under a common translation or rotation.
    """
    expected_shape = (r_sim.shape[0], N_BODIES, 3)
    if r_sim.shape != expected_shape or r_jpl.shape != expected_shape:
        raise ValueError(
            f"Expected both position arrays to have shape {expected_shape}; "
            f"got {r_sim.shape} and {r_jpl.shape}."
        )

    sim_distances = np.empty((r_sim.shape[0], len(BODY_PAIRS)), dtype=float)
    jpl_distances = np.empty_like(sim_distances)

    for pair_index, (i, j) in enumerate(BODY_PAIRS):
        sim_delta = r_sim[:, i, :] - r_sim[:, j, :]
        jpl_delta = r_jpl[:, i, :] - r_jpl[:, j, :]
        sim_distances[:, pair_index] = np.linalg.norm(sim_delta, axis=1) * AU_KM
        jpl_distances[:, pair_index] = np.linalg.norm(jpl_delta, axis=1) * AU_KM

    abs_error = np.abs(sim_distances - jpl_distances)
    relative_error = np.divide(
        abs_error,
        jpl_distances,
        out=np.full_like(abs_error, np.nan),
        where=jpl_distances > 0.0,
    )
    return sim_distances, jpl_distances, abs_error, relative_error


def write_pair_distance_csv(
    path: Path,
    indices: np.ndarray,
    utc_datetimes: np.ndarray,
    sim_distance_km: np.ndarray,
    jpl_distance_km: np.ndarray,
    abs_error_km: np.ndarray,
    relative_error: np.ndarray,
) -> None:
    """Write one row per timestamp and ordered reference/other-body pair."""
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "entry_index", "utc", "reference_body", "other_body",
            "simulation_distance_km", "jpl_distance_km",
            "absolute_distance_error_km", "relative_distance_error",
            "relative_distance_error_percent",
        ])
        for ti, entry_index in enumerate(indices):
            utc_string = utc_datetimes[ti].strftime("%Y-%m-%dT%H:%M:%S")
            for pi, (i, j) in enumerate(BODY_PAIRS):
                rel = relative_error[ti, pi]
                writer.writerow([
                    int(entry_index), utc_string,
                    BODIES[i][0], BODIES[j][0],
                    f"{sim_distance_km[ti, pi]:.12g}",
                    f"{jpl_distance_km[ti, pi]:.12g}",
                    f"{abs_error_km[ti, pi]:.12g}",
                    f"{rel:.12g}",
                    f"{100.0 * rel:.12g}",
                ])


def plot_pair_distance_errors(
    utc_datetimes: np.ndarray,
    relative_error: np.ndarray,
    output_prefix: Path,
) -> None:
    """Plot one panel per reference body, with its 12 distances grouped.

    Every panel uses exactly the same logarithmic color normalization, derived
    once from the complete set of pair errors. This makes colors comparable
    between panels rather than autoscaling each body's errors independently.
    """
    expected_pairs = N_BODIES * (N_BODIES - 1)
    if relative_error.ndim != 2 or relative_error.shape[1] != expected_pairs:
        raise ValueError(
            f"Expected relative_error shape (time, {expected_pairs}); "
            f"got {relative_error.shape}."
        )

    # One global normalization across all reference bodies and all times.
    log_values = np.full(relative_error.shape, np.nan, dtype=float)
    positive = np.isfinite(relative_error) & (relative_error > 0.0)
    if not np.any(positive):
        print("Skipping pair-distance plot: no positive finite relative errors.")
        return
    log_values[positive] = np.log10(relative_error[positive])
    finite_log = log_values[np.isfinite(log_values)]
    vmin, vmax = np.nanpercentile(finite_log, [2, 98])
    if not np.isfinite(vmin) or not np.isfinite(vmax):
        vmin, vmax = np.nanmin(finite_log), np.nanmax(finite_log)
    if vmax <= vmin:
        vmax = vmin + 1.0

    date_numbers = mdates.date2num(utc_datetimes)
    if len(date_numbers) == 1:
        date_numbers = np.array([date_numbers[0] - 0.5, date_numbers[0] + 0.5])
        log_values = np.repeat(log_values, 2, axis=1)

    ncols = 4
    nrows = int(np.ceil(N_BODIES / ncols))
    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(25, 16),
        sharex=True,
        constrained_layout=False,
    )
    axes = np.asarray(axes).ravel()
    image = None

    for reference_index, (ax, (reference_name, _, _)) in enumerate(
        zip(axes, BODIES)
    ):
        # Pairs are stored in reference-body-major order, 12 consecutive rows
        # per reference body. The second body is the y-axis label.
        first = reference_index * (N_BODIES - 1)
        last = first + (N_BODIES - 1)
        panel_values = log_values[:, first:last].T
        other_indices = [i for i in range(N_BODIES) if i != reference_index]
        other_names = [BODIES[i][0] for i in other_indices]

        image = ax.imshow(
            np.ma.masked_invalid(panel_values),
            origin="lower",
            aspect="auto",
            interpolation="nearest",
            extent=(
                date_numbers[0], date_numbers[-1],
                -0.5, len(other_names) - 0.5,
            ),
            cmap="viridis",
            vmin=vmin,
            vmax=vmax,
        )
        ax.set_title(f"{reference_name} → others", fontsize=9)
        ax.set_yticks(np.arange(len(other_names)))
        ax.set_yticklabels(other_names, fontsize=6.5)
        ax.tick_params(axis="x", labelsize=6.5)
        ax.xaxis_date()
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m-%d"))
        ax.grid(False)
        ax.set_ylabel("Other body", fontsize=7)

    # Hide unused 4x4 grid cell.
    for ax in axes[N_BODIES:]:
        ax.set_visible(False)

    fig.supxlabel("UTC", fontsize=9, y=0.035)

    fig.suptitle(
        "Simulation vs JPL: relative inter-body distance error\n"
        "Each panel groups all distances from one body; shared logarithmic color scale",
        fontsize=13,
    )
    if image is not None:
        # Reserve a dedicated strip at the right so the colorbar never covers
        # any of the body panels.
        fig.subplots_adjust(left=0.075, right=0.91, bottom=0.09,
                            top=0.90, wspace=0.38, hspace=0.34)
        colorbar_ax = fig.add_axes([0.935, 0.20, 0.014, 0.62])
        colorbar = fig.colorbar(image, cax=colorbar_ax)
        colorbar.set_label("Relative distance error (%) — logarithmic scale")
        ticks = np.linspace(vmin, vmax, 6)
        colorbar.set_ticks(ticks)
        colorbar.set_ticklabels(
            [f"{100.0 * (10.0 ** value):.3g}%" for value in ticks]
        )

    fig.autofmt_xdate(rotation=30)
    out = output_prefix.with_name(f"{output_prefix.name}_pair_distance_error.png")
    fig.savefig(out, dpi=180, bbox_inches="tight")
    print(f"Saved {out}")
    print(
        "Pair-distance heatmap color limits (global 2nd–98th percentiles): "
        f"{100.0 * 10.0**vmin:.6g}% to {100.0 * 10.0**vmax:.6g}%"
    )
    plt.close(fig)

def write_error_csv(
    path: Path,
    indices: np.ndarray,
    tcb_seconds: np.ndarray,
    tdb_times: Time,
    utc_datetimes: np.ndarray,
    pos_error_km: np.ndarray,
    vel_error_m_s: np.ndarray,
    rel_pos_error: np.ndarray,
    rel_vel_error: np.ndarray,
    ra_sim_deg: np.ndarray,
    dec_sim_deg: np.ndarray,
    ra_jpl_deg: np.ndarray,
    dec_jpl_deg: np.ndarray,
    delta_ra_deg: np.ndarray,
    delta_ra_cosdec_arcsec: np.ndarray,
    delta_dec_arcsec: np.ndarray,
    angular_error_arcsec: np.ndarray,
) -> None:
    """Write one row per timestamp/body to a CSV file."""
    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "entry_index", "utc", "tcb_seconds_since_unix_epoch",
            "tdb_jd", "body", "position_error_km",
            "relative_position_error", "velocity_error_m_s",
            "relative_velocity_error", "ra_sim_deg", "dec_sim_deg",
            "ra_jpl_deg", "dec_jpl_deg", "delta_ra_deg_wrapped",
            "delta_ra_cos_dec_arcsec", "delta_dec_arcsec",
            "angular_separation_arcsec",
        ])
        tdb_jd = np.asarray(tdb_times.jd)
        for ti, entry_index in enumerate(indices):
            utc_string = utc_datetimes[ti].strftime("%Y-%m-%dT%H:%M:%S")
            for bi, (name, _, _) in enumerate(BODIES):
                writer.writerow([
                    int(entry_index),
                    utc_string,
                    f"{tcb_seconds[ti]:.9f}",
                    f"{tdb_jd[ti]:.12f}",
                    name,
                    f"{pos_error_km[ti, bi]:.12g}",
                    f"{rel_pos_error[ti, bi]:.12g}",
                    f"{vel_error_m_s[ti, bi]:.12g}",
                    f"{rel_vel_error[ti, bi]:.12g}",
                    f"{ra_sim_deg[ti, bi]:.12g}",
                    f"{dec_sim_deg[ti, bi]:.12g}",
                    f"{ra_jpl_deg[ti, bi]:.12g}",
                    f"{dec_jpl_deg[ti, bi]:.12g}",
                    f"{delta_ra_deg[ti, bi]:.12g}",
                    f"{delta_ra_cosdec_arcsec[ti, bi]:.12g}",
                    f"{delta_dec_arcsec[ti, bi]:.12g}",
                    f"{angular_error_arcsec[ti, bi]:.12g}",
                ])


def plot_errors(
    utc_datetimes: np.ndarray,
    pos_error_km: np.ndarray,
    vel_error_m_s: np.ndarray,
    delta_ra_cosdec_arcsec: np.ndarray,
    delta_dec_arcsec: np.ndarray,
    angular_error_arcsec: np.ndarray,
    output_prefix: Path,
) -> None:
    """Create per-body Cartesian and geocentric angular-error plots."""
    names = [body[0] for body in BODIES]

    for values, ylabel, title, suffix in [
        (pos_error_km, "Position error (km)", "Simulation vs JPL: position error", "position"),
        (vel_error_m_s, "Velocity error (m/s)", "Simulation vs JPL: velocity error", "velocity"),
        (np.abs(delta_ra_cosdec_arcsec), "|Delta RA cos(Dec)| (arcsec)",
         "Geocentric right-ascension error (east-west component)", "ra_error"),
        (np.abs(delta_dec_arcsec), "|Delta Dec| (arcsec)",
         "Geocentric declination error", "dec_error"),
        (angular_error_arcsec, "Angular separation (arcsec)",
         "Geocentric angular separation: simulation vs JPL", "angular_error"),
    ]:
        fig, axes = plt.subplots(4, 4, figsize=(16, 11), sharex=True)
        axes = axes.ravel()

        for body_index, name in enumerate(names):
            ax = axes[body_index]
            y = np.maximum(values[:, body_index], np.finfo(float).tiny)
            ax.plot(utc_datetimes, y, linewidth=1.0)
            ax.set_title(name)
            ax.set_yscale("log")
            ax.grid(True, which="both", alpha=0.3)
            ax.set_ylabel(ylabel)

        for ax in axes[len(names):]:
            ax.set_visible(False)

        for ax in axes[:len(names)]:
            ax.set_xlabel("UTC")
            ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m-%d"))

        fig.suptitle(title)
        fig.autofmt_xdate(rotation=30)
        fig.tight_layout()
        out = output_prefix.with_name(f"{output_prefix.name}_{suffix}.png")
        fig.savefig(out, dpi=180, bbox_inches="tight")
        print(f"Saved {out}")
        plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compare combined.npy simulation states with JPL Horizons."
    )
    parser.add_argument("start", help="Start UTC, e.g. 2020-01-01T00:00:00")
    parser.add_argument("end", help="End UTC, e.g. 2021-01-01T00:00:00")
    parser.add_argument(
        "--initial-epoch", default="1969-06-28T00:00:00",
        help="Calendar date/time of the MATLAB initial state; "
             "default: 1969-06-28T00:00:00",
    )
    parser.add_argument(
        "--initial-time-scale", choices=("utc", "tt", "tdb", "tcb"),
        default="utc",
        help="Time scale of --initial-epoch; default: utc",
    )
    parser.add_argument("--data", type=Path, default=Path("combined.npy"),
                        help="Path to combined.npy (default: ./combined.npy)")
    parser.add_argument("--stride", type=int, default=30,
                        help="Compare every Nth stored entry; default: 30")
    parser.add_argument("--batch-size", type=int, default=40,
                        help="Number of epochs per Horizons request; default: 40")
    parser.add_argument("--center", choices=("ssb", "sun"), default="ssb",
                        help="Coordinate origin used by simulation: ssb or sun")
    parser.add_argument("--refplane", choices=("earth", "ecliptic"), default="earth",
                        help="Horizons output plane; use earth for equatorial vectors")
    parser.add_argument("--velocity-unit", choices=("au_per_p0", "au_per_day"),
                        default="au_per_p0",
                        help="Stored velocity unit; default au_per_p0, inferred from convert_to_metric()")
    parser.add_argument("--no-tcb-position-scale", action="store_true",
                        help="Do not convert Horizons TDB-compatible positions to TCB-compatible coordinates")
    parser.add_argument("--output", type=Path, default=Path("jpl_comparison"),
                        help="Output prefix; creates a CSV plus Cartesian and RA/Dec error plots")
    args = parser.parse_args()

    if args.batch_size < 1:
        parser.error("--batch-size must be at least 1")

    start_utc = parse_utc(args.start)
    end_utc = parse_utc(args.end)
    try:
        initial_epoch = Time(
            args.initial_epoch, format="isot", scale=args.initial_time_scale
        )
    except ValueError as exc:
        parser.error(
            f"Invalid --initial-epoch {args.initial_epoch!r}; "
            "use YYYY-MM-DDTHH:MM:SS"
        )
    initial_epoch_tcb = (initial_epoch.tcb - TCB_EPOCH).to_value("sec")
    first_sample_tcb = initial_epoch_tcb + SAMPLE_DT_TCB

    data = np.load(args.data, mmap_mode="r")
    if data.ndim != 2 or data.shape[1] not in (N_COLUMNS - 1, N_COLUMNS):
        raise ValueError(
            f"Expected {args.data} to have shape (N, {N_COLUMNS - 1}) or "
            f"(N, {N_COLUMNS}); got {data.shape}."
        )

    indices = select_simulation_indices(
        data_length=data.shape[0],
        start_utc=start_utc,
        end_utc=end_utc,
        stride=args.stride,
        initial_epoch_tcb=initial_epoch_tcb,
    )

    tcb_seconds = first_sample_tcb + indices.astype(float) * SAMPLE_DT_TCB
    tcb_times = tcb_seconds_to_time(tcb_seconds)
    tdb_times = tcb_times.tdb
    utc_datetimes = tcb_times.utc.to_datetime()

    print(
        f"Initial-condition epoch ({args.initial_time_scale.upper()}): "
        f"{initial_epoch.isot}"
    )
    print(f"Initial-condition epoch (UTC): {initial_epoch.utc.isot}")
    print(f"First stored sample (UTC): {tcb_seconds_to_time(first_sample_tcb).utc.isot}")
    print("Comparison frame: FK5, J2000.0 (Horizons ICRS states transformed)")
    print("Sky coordinates: geometric geocentric RA/Dec (target minus Earth; no light-time/aberration)")
    print(f"P0: {P0:.12g} days")
    print(f"Stored sample interval: {SAMPLE_DT_TCB:.9f} TCB seconds")
    print(f"Selected {len(indices)} of {data.shape[0]} stored entries")
    print(f"First selected sample (UTC): {tcb_times[0].utc.isot}")
    print(f"Last selected sample  (UTC): {tcb_times[-1].utc.isot}")
    print(f"First selected sample (TDB): {tdb_times[0].isot}")
    print(f"Last selected sample  (TDB): {tdb_times[-1].isot}")

    r_sim, v_sim = unpack_simulation_rows(
        data=data,
        indices=indices,
        velocity_unit=args.velocity_unit,
        coordinate_center=args.center,
    )

    horizons_center = "@0" if args.center == "ssb" else "@10"
    r_jpl, v_jpl = query_horizons(
        tdb_jd=np.asarray(tdb_times.jd),
        center=horizons_center,
        refplane=args.refplane,
        batch_size=args.batch_size,
    )

    if not args.no_tcb_position_scale:
        # x_TDB = (1 - LB) x_TCB, so convert the Horizons positions to TCB units.
        r_jpl /= TCB_TDB_LENGTH_FACTOR
        # The same factor applies to time and length, so AU/day velocities
        # have the same numerical value in TDB- and TCB-compatible units.

    # Compare every ordered inter-body separation (156 entries for 13 bodies).
    (
        pair_sim_distance_km,
        pair_jpl_distance_km,
        pair_distance_error_km,
        pair_relative_distance_error,
    ) = interbody_distance_errors(r_sim, r_jpl)

    delta_r = r_sim - r_jpl
    delta_v = v_sim - v_jpl

    # Geocentric directions: subtract the Earth barycentric/heliocentric
    # position independently in the simulation and Horizons state arrays.
    (
        ra_sim_deg,
        dec_sim_deg,
        ra_jpl_deg,
        dec_jpl_deg,
        delta_ra_deg,
        delta_ra_cosdec_arcsec,
        delta_dec_arcsec,
        angular_error_arcsec,
    ) = geocentric_radec_errors(r_sim, r_jpl)

    pos_error_au = np.linalg.norm(delta_r, axis=2)
    vel_error_au_day = np.linalg.norm(delta_v, axis=2)
    # The MATLAB program reconstructs the Sun's position but does not store
    # its velocity. Its three velocity slots are zeros, not physical values.
    sun_index = next(i for i, body in enumerate(BODIES) if body[0] == "Sun")
    vel_error_au_day[:, sun_index] = np.nan
    pos_error_km = pos_error_au * AU_KM
    vel_error_m_s = vel_error_au_day * AU_M / SECONDS_PER_DAY

    jpl_r_norm = np.linalg.norm(r_jpl, axis=2)
    jpl_v_norm = np.linalg.norm(v_jpl, axis=2)
    rel_pos_error = np.divide(
        pos_error_au, jpl_r_norm,
        out=np.full_like(pos_error_au, np.nan), where=jpl_r_norm > 0
    )
    rel_vel_error = np.divide(
        vel_error_au_day, jpl_v_norm,
        out=np.full_like(vel_error_au_day, np.nan), where=jpl_v_norm > 0
    )

    csv_path = args.output.with_suffix(".csv")
    write_error_csv(
        csv_path, indices, tcb_seconds, tdb_times, utc_datetimes,
        pos_error_km, vel_error_m_s, rel_pos_error, rel_vel_error,
        ra_sim_deg, dec_sim_deg, ra_jpl_deg, dec_jpl_deg,
        delta_ra_deg, delta_ra_cosdec_arcsec, delta_dec_arcsec,
        angular_error_arcsec,
    )
    print(f"Saved {csv_path}")

    pair_csv_path = args.output.with_name(f"{args.output.name}_pair_distances.csv")
    write_pair_distance_csv(
        pair_csv_path, indices, utc_datetimes,
        pair_sim_distance_km, pair_jpl_distance_km,
        pair_distance_error_km, pair_relative_distance_error,
    )
    print(f"Saved {pair_csv_path}")

    plot_pair_distance_errors(
        utc_datetimes, pair_relative_distance_error, args.output
    )

    plot_errors(
        utc_datetimes,
        pos_error_km,
        vel_error_m_s,
        delta_ra_cosdec_arcsec,
        delta_dec_arcsec,
        angular_error_arcsec,
        args.output,
    )

    print("\nMedian errors over selected interval:")
    for body_index, (name, _, _) in enumerate(BODIES):
        cartesian_summary = (
            f"position = {np.nanmedian(pos_error_km[:, body_index]):.6g} km,  "
            f"velocity = {np.nanmedian(vel_error_m_s[:, body_index]):.6g} m/s"
        )
        if name == "Earth":
            print(f"{name:8s}  {cartesian_summary}; geocentric RA/Dec = n/a (Earth is the origin)")
            continue
        print(
            f"{name:8s}  "
            f"{cartesian_summary},  "
            f"|Delta RA cos(Dec)| = {np.nanmedian(np.abs(delta_ra_cosdec_arcsec[:, body_index])):.6g} arcsec,  "
            f"|Delta Dec| = {np.nanmedian(np.abs(delta_dec_arcsec[:, body_index])):.6g} arcsec,  "
            f"angular separation = {np.nanmedian(angular_error_arcsec[:, body_index]):.6g} arcsec"
        )

    print("\nMedian inter-body distance errors (grouped by reference body):")
    for reference_index, (reference_name, _, _) in enumerate(BODIES):
        first = reference_index * (N_BODIES - 1)
        last = first + (N_BODIES - 1)
        print(f"\n{reference_name}:")
        for pair_index in range(first, last):
            i, j = BODY_PAIRS[pair_index]
            median_abs = np.nanmedian(pair_distance_error_km[:, pair_index])
            median_rel = 100.0 * np.nanmedian(
                pair_relative_distance_error[:, pair_index]
            )
            print(
                f"  to {BODIES[j][0]:8s}  "
                f"median |distance error| = {median_abs:.6g} km,  "
                f"median relative error = {median_rel:.6g}%"
            )


if __name__ == "__main__":
    main()
