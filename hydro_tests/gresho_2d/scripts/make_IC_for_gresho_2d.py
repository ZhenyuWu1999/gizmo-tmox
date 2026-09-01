#!/usr/bin/env python3

import argparse
from pathlib import Path

import h5py
import numpy as np

###############################################################################
# Generates a GIZMO IC file for the 2D Gresho vortex.
# This version follows the SWIFT workflow: read a pre-relaxed glass plane,
# keep its positions/IDs, assign equal masses, and then write the Gresho
# velocity and internal-energy profiles on top.
###############################################################################

SCRIPT_DIR = Path(__file__).resolve().parent
TEST_DIR = SCRIPT_DIR.parent

resolution = 48
gamma = 5.0 / 3.0
density = 1.0
pressure_offset = 0.0
double_precision = False

def load_glass_plane(path):
    with h5py.File(path, "r") as handle:
        coords = np.asarray(handle["/PartType0/Coordinates"][:, :], dtype=np.float64)
        ids = np.asarray(handle["/PartType0/ParticleIDs"][:]).reshape(-1)
        box_attr = handle["/Header"].attrs["BoxSize"]

    box_array = np.asarray(box_attr, dtype=np.float64).reshape(-1)
    boxsize = float(box_array[0])
    return coords, ids, boxsize


def compute_gresho_fields(coords, boxsize, gamma, density, pressure_offset):
    x = coords[:, 0] - 0.5 * boxsize
    y = coords[:, 1] - 0.5 * boxsize
    radius = np.sqrt(x ** 2 + y ** 2)

    velocity_phi = np.zeros_like(radius)
    pressure = np.full_like(radius, pressure_offset)

    inner = radius < 0.2
    middle = (radius >= 0.2) & (radius < 0.4)
    outer = radius >= 0.4

    velocity_phi[inner] = 5.0 * radius[inner]
    velocity_phi[middle] = 2.0 - 5.0 * radius[middle]
    velocity_phi[outer] = 0.0

    pressure[inner] += 5.0 + 12.5 * radius[inner] ** 2
    pressure[middle] += (
        9.0
        + 12.5 * radius[middle] ** 2
        - 20.0 * radius[middle]
        + 4.0 * np.log(radius[middle] / 0.2)
    )
    pressure[outer] += 3.0 + 4.0 * np.log(2.0)

    velocities = np.zeros((coords.shape[0], 3), dtype=np.float64)
    nonzero = radius > 0.0
    velocities[nonzero, 0] = -velocity_phi[nonzero] * y[nonzero] / radius[nonzero]
    velocities[nonzero, 1] = velocity_phi[nonzero] * x[nonzero] / radius[nonzero]

    internal_energy = pressure / (density * (gamma - 1.0))
    return velocities, internal_energy


def write_gizmo_ic(
    output_path,
    coords,
    ids,
    boxsize,
    density,
    gamma,
    pressure_offset,
    double_precision,
):
    velocities, internal_energy = compute_gresho_fields(
        coords, boxsize, gamma, density, pressure_offset
    )

    num_part = coords.shape[0]
    masses = np.full(num_part, density * boxsize ** 2 / float(num_part), dtype=np.float64)

    output_path.parent.mkdir(parents=True, exist_ok=True)

    float_dtype = np.float64 if double_precision else np.float32
    numpart = np.array([num_part, 0, 0, 0, 0, 0], dtype=np.int32)

    with h5py.File(output_path, "w") as handle:
        header = handle.create_group("Header")
        part0 = handle.create_group("PartType0")

        header.attrs.create("BoxSize", float(boxsize))
        header.attrs.create("Flag_Cooling", 0)
        header.attrs.create("Flag_DoublePrecision", int(double_precision))
        header.attrs.create("Flag_Feedback", 0)
        header.attrs.create("Flag_IC_Info", 0)
        header.attrs.create("Flag_Metals", 0)
        header.attrs.create("Flag_Sfr", 0)
        header.attrs.create("Flag_StellarAge", 0)
        header.attrs.create("HubbleParam", 1.0)
        header.attrs.create("MassTable", np.zeros(6, dtype=np.float64))
        header.attrs.create("NumFilesPerSnapshot", 1)
        header.attrs.create("NumPart_ThisFile", numpart)
        header.attrs.create("NumPart_Total", numpart.astype(np.uint32))
        header.attrs.create("NumPart_Total_HighWord", np.zeros(6, dtype=np.uint32))
        header.attrs.create("Omega0", 0.0)
        header.attrs.create("OmegaLambda", 0.0)
        header.attrs.create("Redshift", 0.0)
        header.attrs.create("Time", 0.0)

        part0.create_dataset("Coordinates", data=coords.astype(float_dtype))
        part0.create_dataset("Density", data=np.full(num_part, density, dtype=float_dtype))
        part0.create_dataset("InternalEnergy", data=internal_energy.astype(float_dtype))
        part0.create_dataset("Masses", data=masses.astype(float_dtype))
        part0.create_dataset("ParticleIDs", data=ids.astype(np.uint32))
        part0.create_dataset("Velocities", data=velocities.astype(float_dtype))


def main():
    parser = argparse.ArgumentParser(
        description="Generate a GIZMO Gresho IC from a SWIFT glass plane."
    )
    parser.add_argument(
        "--glass",
        type=Path,
        default=Path.home()
        / "SWIFT"
        / "examples"
        / "HydroTests"
        / "GreshoVortex_2D"
        / f"glassPlane_{resolution}.hdf5",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=TEST_DIR / "ICs" / f"gresho_ics_glass{resolution}.hdf5",
    )
    args = parser.parse_args()

    glass_path = args.glass.expanduser().resolve()
    output_path = args.output.expanduser().resolve()
    if not glass_path.is_file():
        parser.error(f"glass file does not exist: {glass_path}")

    coords, ids, boxsize = load_glass_plane(glass_path)
    write_gizmo_ic(
        output_path,
        coords,
        ids,
        boxsize,
        density,
        gamma,
        pressure_offset,
        double_precision,
    )

    print(f"Read glass plane: {glass_path}")
    print(f"Wrote {output_path}")
    print(f"resolution={resolution}")
    print(f"num_particles={coords.shape[0]}")
    print(f"gamma={gamma}")
    print(f"InitCondFile value for GIZMO params: {output_path.with_suffix('')}")


if __name__ == "__main__":
    main()
