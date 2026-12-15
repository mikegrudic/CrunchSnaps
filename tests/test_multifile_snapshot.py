"""A multi-file snapshot (snapdir_NNN/snapshot_NNN.K.hdf5) must read and render exactly like
the same particles written to one file.  Chunks may lack a particle type entirely."""

import os

import h5py
import numpy as np
from PIL import Image

from CrunchSnaps import DoTasksForSimulation, SinkVisSigmaGas
from CrunchSnaps.CrunchSnaps import GetSnapData
from CrunchSnaps.misc_functions import get_snapshot_time_dict, normalize_snapshot_paths, snapnum_from_path
from CrunchSnaps.sinkvis2 import _sink_ids_by_mass

N_GAS, N_SINK = 3000, 5


def particles(seed=0):
    rng = np.random.default_rng(seed)
    gas = {
        "Coordinates": rng.uniform(size=(N_GAS, 3)),
        "Masses": rng.uniform(0.5, 1.5, N_GAS) / N_GAS,
        "ParticleIDs": rng.permutation(np.arange(1, N_GAS + 1, dtype=np.uint64)),
        "KernelMaxRadius": np.full(N_GAS, 2.0 * N_GAS ** (-1.0 / 3)),
    }
    sinks = {
        "Coordinates": 0.5 + rng.uniform(-0.1, 0.1, size=(N_SINK, 3)),
        "Masses": rng.uniform(1, 10, N_SINK),
        "Sink_Mass": rng.uniform(1, 10, N_SINK),
        "ParticleIDs": np.arange(N_GAS + 1, N_GAS + N_SINK + 1, dtype=np.uint64),
    }
    return gas, sinks


def write_file(path, gas, sinks, nfiles=1):
    with h5py.File(path, "w") as F:
        h = F.create_group("Header")
        h.attrs["NumPart_ThisFile"] = np.array([len(gas["Masses"]), 0, 0, 0, 0, len(sinks["Masses"])], np.uint32)
        h.attrs["NumFilesPerSnapshot"] = nfiles
        h.attrs["Time"] = 0.25
        h.attrs["BoxSize"] = 1.0
        h.attrs["UnitLength_In_CGS"] = 3.085678e18
        h.attrs["UnitMass_In_CGS"] = 1.989e33
        h.attrs["UnitVelocity_In_CGS"] = 1e5
        for name, fields in (("PartType0", gas), ("PartType5", sinks)):
            if len(fields["Masses"]):  # GIZMO omits the group for types absent from a chunk
                g = F.create_group(name)
                for k, v in fields.items():
                    g.create_dataset(k, data=v)


def write_pair(tmp_path):
    gas, sinks = particles()
    single = str(tmp_path / "single" / "snapshot_007.hdf5")
    os.makedirs(os.path.dirname(single))
    write_file(single, gas, sinks)

    snapdir = str(tmp_path / "multi" / "snapdir_007")
    os.makedirs(snapdir)
    gas_cuts = [0, 1000, 2200, N_GAS]
    sink_cuts = [0, N_SINK, N_SINK, N_SINK]  # chunks 1 and 2 hold no sinks
    for k in range(3):
        write_file(
            os.path.join(snapdir, f"snapshot_007.{k}.hdf5"),
            {f: v[gas_cuts[k] : gas_cuts[k + 1]] for f, v in gas.items()},
            {f: v[sink_cuts[k] : sink_cuts[k + 1]] for f, v in sinks.items()},
            nfiles=3,
        )
    return single, snapdir


FIELDS = [
    "PartType0/Coordinates",
    "PartType0/Masses",
    "PartType0/ParticleIDs",
    "PartType0/KernelMaxRadius",
    "PartType5/Coordinates",
    "PartType5/Sink_Mass",
    "PartType5/ParticleIDs",
    "PartType4/Masses",
]


def test_snapdir_reads_like_single_file(tmp_path):
    single, snapdir = write_pair(tmp_path)
    a = GetSnapData(single, FIELDS, 0)
    b = GetSnapData(snapdir, FIELDS, 0)
    assert b["PartType4/Masses"] is None
    for f in FIELDS[:-1]:
        np.testing.assert_array_equal(a[f], b[f], err_msg=f)
    assert len(b["PartType0/Masses"]) == N_GAS


def test_snapdir_paths_and_times(tmp_path):
    _, snapdir = write_pair(tmp_path)
    assert snapnum_from_path(snapdir) == 7
    assert snapnum_from_path(snapdir + "/") == 7
    chunks = [os.path.join(snapdir, f"snapshot_007.{k}.hdf5") for k in range(3)]
    assert normalize_snapshot_paths(chunks) == [snapdir]
    assert get_snapshot_time_dict([snapdir]) == {7: 0.25}
    assert _sink_ids_by_mass(snapdir) == _sink_ids_by_mass(snapdir.replace("multi/snapdir_007", "single/snapshot_007.hdf5"))


def test_snapdir_renders_like_single_file(tmp_path):
    single, snapdir = write_pair(tmp_path)
    images = []
    for snap in (single, snapdir):
        out = os.path.join(os.path.dirname(snap), "out")
        os.makedirs(out)
        DoTasksForSimulation(
            snaps=[snap],
            task_types=[SinkVisSigmaGas],
            task_params=dict(
                center=[0.5, 0.5, 0.5],
                rmax=0.5,
                res=64,
                threads=1,
                realstars=False,
                no_timestamp=True,
                no_size_scale=True,
                backend="PIL",
                outputfolder=out,
            ),
            nproc=1,
        )
        pngs = [f for f in os.listdir(out) if f.endswith(".png")]
        assert len(pngs) == 1, pngs
        images.append(np.asarray(Image.open(os.path.join(out, pngs[0]))))
    np.testing.assert_array_equal(images[0], images[1])
