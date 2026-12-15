"""Narrowband composite: three emission-line maps from starforge_tools.emission, ray-traced through dust.

Scene: a photoionized sphere inside cold neutral gas.
"""

import os

import numpy as np
import pytest

pytest.importorskip("starforge_tools.emission")

from CrunchSnaps.snapshot_tasks import SinkVisNarrowbandComposite

SOLAR = [0.0142, 0.27, 2.53e-3, 7.41e-4, 6.13e-3, 1.34e-3, 7.57e-4, 7.12e-4, 3.31e-4, 6.87e-5, 1.38e-3]


def make_snapdata(N=8000, seed=0):
    rng = np.random.default_rng(seed)
    x = rng.uniform(size=(N, 3))
    ionized = np.sum((x - 0.5) ** 2, axis=1) < 0.25**2
    photon_energy = np.zeros((N, 5))
    photon_energy[ionized, 0] = 1e-6
    return {
        "Header": {"BoxSize": 1.0, "UnitMass_In_CGS": 1.989e33, "UnitLength_In_CGS": 3.085678e18,
                   "UnitVelocity_In_CGS": 1e5},
        "PartType0/Coordinates": x,
        "PartType0/Masses": np.full(N, 10.0 / N),
        "PartType0/Density": np.full(N, 10.0),
        "PartType0/KernelMaxRadius": np.full(N, 2.0 * N ** (-1.0 / 3)),
        "PartType0/Temperature": np.where(ionized, 9e3, 30.0),
        "PartType0/ElectronAbundance": np.where(ionized, 1.1, 1e-6),
        "PartType0/HII": np.where(ionized, 0.999, 1e-7),
        "PartType0/NeutralHydrogenAbundance": np.where(ionized, 1e-3, 1.0),
        "PartType0/MolecularMassFraction": np.where(ionized, 0.0, 0.5),
        "PartType0/Metallicity": np.tile(SOLAR, (N, 1)),
        "PartType0/PhotonEnergy": photon_energy,
    }, ionized


def run_narrowband(tmp_path, snapdata, **params):
    p = dict(
        center=[0.5, 0.5, 0.5],
        rmax=0.5,
        res=64,
        threads=1,
        realstars=False,
        no_stars=True,
        no_timestamp=True,
        no_size_scale=True,
        outputfolder=str(tmp_path),
    )
    p.update(params)
    task = SinkVisNarrowbandComposite(p)
    task.SetupCameraBasis()
    task.SetupCoordsAndWeights(snapdata)
    task.GenerateMaps(snapdata)
    task.MakeImages(snapdata)
    return task


def test_lines_trace_the_ionized_gas(tmp_path):
    snapdata, _ = make_snapdata()
    task = run_narrowband(tmp_path, snapdata)
    lines = task.maps[task._map_key]
    assert lines.shape == (64, 64, 3) and np.all(np.isfinite(lines)) and np.all(lines >= 0)
    assert os.path.isfile(task.params["filename"])
    centre, corner = lines[24:40, 24:40].mean(axis=(0, 1)), lines[:6, :6].mean(axis=(0, 1))
    assert np.all(centre > 0) and np.all(corner < 1e-6 * centre)


def test_intensity_is_luminosity_per_area(tmp_path):
    """With negligible dust, the map integrates to the total line luminosity over 4 pi."""
    from starforge_tools.emission import line_luminosity

    snapdata, _ = make_snapdata()
    snapdata["PartType0/Metallicity"] = np.tile(SOLAR, (8000, 1)) * 1e-4
    task = run_narrowband(tmp_path, snapdata)
    lines = task.maps[task._map_key]
    pixel_area = (1.0 / 63) ** 2
    L = line_luminosity(snapdata, task.params["narrowband_lines"].split(",")).sum(axis=0)
    assert np.allclose(lines.sum(axis=(0, 1)) * pixel_area * 4 * np.pi, L, rtol=0.05)


def test_dust_attenuates(tmp_path):
    """30x the cold gas column all around the ionized sphere dims every line, the bluest ([O III], last) the most."""
    snapdata, ionized = make_snapdata()
    clear = run_narrowband(tmp_path / "clear", snapdata)
    snapdata["PartType0/Masses"] = np.where(ionized, 1.0, 30.0) * snapdata["PartType0/Masses"]
    dusty = run_narrowband(tmp_path / "dusty", snapdata)
    centre = lambda task: task.maps[task._map_key][24:40, 24:40].sum(axis=(0, 1))
    ratio = centre(dusty) / centre(clear)
    assert np.all(ratio < 0.8) and ratio[2] < ratio[0] and ratio[2] < ratio[1]


def test_line_choice_and_cache_key(tmp_path):
    snapdata, _ = make_snapdata()
    default = run_narrowband(tmp_path, snapdata)
    swapped = run_narrowband(tmp_path, snapdata, narrowband_lines="O3_5007,Halpha,S2_6716+6731")
    assert default._map_key != swapped._map_key
    a, b = default.maps[default._map_key], swapped.maps[swapped._map_key]
    assert np.allclose(a[:, :, 2], b[:, :, 0]) and np.allclose(a[:, :, 0], b[:, :, 2])
    with pytest.raises(ValueError):
        run_narrowband(tmp_path, snapdata, narrowband_lines="O3_5007,Halpha")


def test_line_colors(tmp_path):
    """Each stretched line is drawn in its own colour; the identity palette is plain R,G,B channels."""
    from PIL import Image

    snapdata, _ = make_snapdata()
    image = lambda task: np.asarray(Image.open(task.params["filename"]).convert("RGB"), dtype=float) / 255
    plain = run_narrowband(tmp_path / "plain", snapdata, narrowband_colors="1,0,0,0,1,0,0,0,1", narrowband_contrast="1,1,1",
                           narrowband_stretch=0)
    lines = plain.maps[plain._map_key]
    stretched = np.dstack([c / (np.percentile(c, 99) + c) for c in np.moveaxis(lines, 2, 0)])[::-1]
    assert np.abs(image(plain) - stretched).max() < 2 / 255
    gold = run_narrowband(tmp_path / "gold", snapdata, narrowband_colors=(0, 0, 0, 1.0, 0.72, 0.22, 0, 0, 0),
                          narrowband_contrast=(1, 2, 1), narrowband_stretch=0)
    expected = stretched[:, :, 1:2] ** 2 * np.array([1.0, 0.72, 0.22])
    assert np.abs(image(gold) - expected).max() < 2 / 255
    with pytest.raises(ValueError):
        run_narrowband(tmp_path / "bad", snapdata, narrowband_colors="1,0,0")


def test_stretch_keeps_colours(tmp_path):
    """The asinh stretch brightens faint pixels by the same factor in all three channels, so their colour is kept."""
    from PIL import Image

    snapdata, _ = make_snapdata()
    image = lambda task: np.asarray(Image.open(task.params["filename"]).convert("RGB"), dtype=float) / 255
    plain = image(run_narrowband(tmp_path / "plain", snapdata, narrowband_stretch=0))
    stretched = image(run_narrowband(tmp_path / "stretched", snapdata, narrowband_stretch=0.1))
    peak = plain.max(axis=2)
    faint = (peak > 20 / 255) & (peak < 0.2) & (stretched.max(axis=2) < 1)  # above 8-bit rounding, unsaturated
    assert faint.sum() > 10
    assert np.all(stretched[faint].sum(axis=1) > 1.5 * plain[faint].sum(axis=1))
    colour = lambda rgb: rgb / rgb.sum(axis=1, keepdims=True)
    assert np.abs(colour(stretched[faint]) - colour(plain[faint])).max() < 0.05

def test_perspective(tmp_path):
    """Gas in front of the camera must show up (it has z < 0 in the camera frame)."""
    snapdata, _ = make_snapdata()
    task = run_narrowband(tmp_path, snapdata, camera_distance=2.0)
    lines = task.maps[task._map_key]
    assert np.all(np.isfinite(lines)) and np.all(lines[24:40, 24:40].mean(axis=(0, 1)) > 0)
