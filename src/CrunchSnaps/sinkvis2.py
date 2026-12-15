"""
Usage:
  SinkVis2 <args>... [options]

Options:
    -h --help                    Show this screen.
    --tasks=<task1,task2...>     Comma-separated list of tasks (alternative to positional args)
                                 Built-in: SigmaGas, HubbleSHO, CoolMap
                                 Custom: SurfaceDensity(expr), Projection(expr),
                                         ProjectedAverage(expr), Slice(expr)
                                 Wrap a vector field in LOS() for its signed
                                 line-of-sight component (+ = receding), e.g.
                                 ProjectedAverage(LOS(Velocities))
    --rmax=<pc>                  Half-width of the field of view; defaults to mass-weighted spatial extent of gas. FOV/2 in radians if camera_dist is <inf
    --no_stars                   Hide sink particles
    --no_overwrite               Skip rendering if the output file already exists
    --backend=<b>                matplotlib vs PIL [default: matplotlib]
    --id_mask=<file>            .npy file containing the gas particle IDs to be plotted
    --dir=<x,y,z>                Coordinate direction to orient the image along. Accepts x, y, z (or +x/-x, +y/-y, +z/-z for explicit sign) or a vector. [default: z]
    --target_time=<f>            Render a single image at this simulation time, interpolating between bounding snapshots
    --limits=<min,max>           Dynamic range of surface density colormap
    --v_limits=<min,max>         Dynamic range of kinematic map in km/s
    --SHO_RGB_norm=<f>           Normalization constant for narrow band plot, set automatically by default. If a vector is provided, then each channel is normalized by the correponding component [default: 0.0]
    --narrowband_lines=<l1,l2,l3>  The three emission lines of HubbleSHO, e.g. O3_5007 or S2_6716+6731 (any line
                                 starforge_tools.emission can tabulate) [default: S2_6716+6731,Halpha,O3_5007]
    --narrowband_colors=<9 numbers>  R,G,B colour of each of the three lines. The default draws H-alpha in gold so
                                 that ionization fronts are gold-brown and the [O III] interior blue; 1,0,0,0,1,0,0,0,1
                                 puts the lines straight into the red, green and blue channels
                                 [default: 0.5,0.12,0.06,1,0.72,0.22,0,0.6,1]
    --narrowband_contrast=<c1,c2,c3>  Power applied to each stretched line before colouring; above 1 suppresses the
                                 line's faint emission [default: 1,1.3,0.85]
    --narrowband_stretch=<beta>  asinh stretch of the composite's brightness, the same in all three channels so faint
                                 gas keeps its colour: brightness b becomes asinh(b/beta)/asinh(1/beta). Smaller beta
                                 lifts faint emission and dust lanes more; 0 is off [default: 0.1]
    --camera_distance=<D>        Camera distance if perspective rendering is required [default: inf]
    --camera_up=<x,y,z>          Camera up vector [default: None]
    --pan=<deg>                  Pan angle in degrees (rotation about Y axis) [default: 0]
    --tilt=<deg>                 Tilt angle in degrees (rotation about X axis) [default: 0]
    --freeze_rotation=<num1,num2,...> Snapshot numbers at which to add a freeze-frame rotation [default: None]
    --cmap=<name>                Name of colormap to use [default: viridis]
    --cool_cmap=<name>           Name of colormap to use for plot_cool_map, defaults to same as cmap [default: magma]
    --interp_fac=<N>             Number of interpolating frames per snapshot [default: 1]
    --np=<N>                     Number of processors to run on [default: 1]
    --np_render=<N>              Number of threads for rendering (-1 uses all available cores divided by --np) [default: -1]
    --res=<N>                    Image resolution [default: 1024]
    --center=<s>                 Center of the image. Argument can include 3D comma-separated coordinates, a particle
                                 ID, 'densest' to center on the densest gas, 'median' to center on the median gas cell
                                 position, 'massive' to center on the most-massive star, 'sink_ID=<id>' to center on a
                                 specific sink, or 'each_sink' to render one image per sink particle, tagged with the
                                 sink ID in the filename [default: None]
    --outputfolder=<name>        Specifies the folder to save the images and movies to [default: .]
    --no_timestamp               Flag, if set no timestamp will be put on the images
    --no_size_scale              Flag, if set no size scale will be put on the images
    --draw_axes                  Flag, draw an x/y/z orientation triad in the top right
    --no_colorbar                Flag, if set no colorbar will be put on surface density images
    --rescale_hsml=<f>           Factor by which the smoothing lengths of the particles are rescaled [default: 1]
    --recompute_hsml             Flag, recompute gas kernel radii with meshoid instead of using snapshot values
    --no_map_cache               Flag, disable the .maps cache entirely (no reads or writes); saves time and
                                 disk on one-shot runs where maps will never be reused
    --gpu=<mode>                 Deposit maps on the GPU in single precision: 'on' requires a CUDA device, 'auto'
                                 uses one if available and falls back to the CPU otherwise, 'off' always uses the
                                 CPU. Slices are CPU-only either way, as meshoid has no GPU kernel for them
                                 [default: off]
    --sparse_snaps               Flag, if enabled then corrections are applied to the interpolation algorithm to make the movies from sensitive maps (e.g. SHO narrowband) less flickery
    --equal_frame_times          Ensure frames in render sequence are equally spaced, even if snapshot times are not
    --outflow_only               Only show gas moving away from the nearest star
    --realstars                  Use realistic PSFs for stars
    --realstars_lum_exp=<f>      Exponent p such that luminosities are rescaled by raising to that power [default: 1.0]
    --realstars_max_lum=<f>      Maximum stellar luminosity in realistic PSF rendering [default: 1.0e3]
    --realstars_opacity=<f>      Opacity scaling factor for realstars [default: 1.0]
    --supersample=<N>            Anti-aliasing supersampling factor for Slice renders [default: 2]
    --order=<N>                  Reconstruction order for Slice renders (0=nearest, 1=linear) [default: 0]
    --unit_length=<f>            Override UnitLength_In_CGS from snapshot header
    --unit_mass=<f>              Override UnitMass_In_CGS from snapshot header
    --unit_velocity=<f>          Override UnitVelocity_In_CGS from snapshot header
    --unit_B=<f>                 Magnetic field unit in Gauss (default: 1, i.e. B stored in Gauss)
    --make_movie                 Stitch rendered frames into a 24fps mp4 movie using ffmpeg
    --fps=<N>                    Frames per second for movie [default: 24]
"""

import contextlib
import io
import os

# Rendering is headless; without this, matplotlib's backend auto-probe opens X11
# connections when DISPLAY is set (e.g. SSH forwarding), which can kill fragile
# SSH clients -- observed collapsing a VS Code Remote tunnel via Windows OpenSSH 7.7.
os.environ.setdefault("MPLBACKEND", "Agg")

from docopt import docopt
from natsort import natsorted
import numpy as np
import CrunchSnaps
from CrunchSnaps.CrunchSnaps import make_movie
from CrunchSnaps.misc_functions import *

taskdict = {
    "SigmaGas": CrunchSnaps.SinkVisSigmaGas,
    "HubbleSHO": CrunchSnaps.SinkVisNarrowbandComposite,
    "CoolMap": CrunchSnaps.SinkVisCoolMap,
}

# map task names to their output filename prefixes
task_prefix = {
    "SigmaGas": "SurfaceDensity",
    "HubbleSHO": "NarrowbandComposite",
    "CoolMap": "CoolMap",
}

import re


def _split_tasks(s):
    """Split a comma-separated task list, ignoring commas inside brackets/parens."""
    parts, depth, start = [], 0, 0
    for i, ch in enumerate(s):
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        elif ch == "," and depth == 0:
            parts.append(s[start:i])
            start = i + 1
    parts.append(s[start:])
    return parts


def _resolve_task(spec):
    """Resolve a task spec string to (task_class, extra_params, movie_prefix).

    Handles both built-in names ('SigmaGas') and custom field expressions
    like 'SurfaceDensity(Masses*InternalEnergy)'.
    """
    if spec in taskdict:
        return taskdict[spec], {}, task_prefix[spec]

    parsed = CrunchSnaps.parse_custom_task(spec)
    if parsed is not None:
        render_mode, field_expr = parsed
        safe_expr = re.sub(r"[^\w]", "_", field_expr)
        prefix = f"{render_mode}_{safe_expr}"
        extra = {"_render_mode": render_mode, "_field_expr": field_expr}
        return CrunchSnaps.SinkVisCustomField, extra, prefix

    # Bare derived-field name (e.g. 'DivergenceError') — default to Slice
    if spec in CrunchSnaps.DERIVED_FIELDS:
        return _resolve_task(f"Slice({spec})")

    raise ValueError(
        f"Unknown task '{spec}'. Use a built-in name ({', '.join(taskdict)}) "
        f"or a custom expression like SurfaceDensity(Masses*Temperature)"
    )


EACH_SINK = "each_sink"


def _sink_ids_by_mass(path):
    """IDs of the sink particles in a snapshot, most massive first."""
    import h5py

    ids, m = [], []
    for f in snapshot_files(path):
        with h5py.File(f, "r") as F:
            if "PartType5" not in F or "ParticleIDs" not in F["PartType5"]:
                continue
            ids.append(np.array(F["PartType5/ParticleIDs"]))
            m_field = next((k for k in ("Sink_Mass", "BH_Mass", "Masses") if k in F["PartType5"]), None)
            m.append(np.array(F["PartType5/" + m_field]) if m_field else np.zeros(len(ids[-1])))
    if not ids:
        return []
    ids, m = np.concatenate(ids), np.concatenate(m)
    return [int(i) for i in ids[m.argsort(kind="stable")[::-1]]]


def _expand_each_sink(p):
    """Expand --center=each_sink into one frame per sink particle.

    Every frame becomes N frames with the same Time - one per sink in the
    snapshot that frame came from - centered on that sink and tagged with its
    ID.  Frames at the same time stay adjacent in the list, which is what
    DoTasksForSimulation needs to batch them onto one snapshot read.

    Sinks are identified by ID rather than by mass rank, so a given sink keeps
    its own filename series across a movie even as the mass ordering changes.
    """
    expanded, id_cache = [], {}
    for d in p:
        path = d.get("_snapshot_file")
        if path not in id_cache:
            id_cache[path] = _sink_ids_by_mass(path)
            if not id_cache[path]:
                print(f"Warning: no sink particles in {path}, nothing to center on")
        for sink_id in id_cache[path]:
            d2 = d.copy()
            d2["center"] = "sink_ID=%d" % sink_id
            d2["filename_tag"] = "sink%d" % sink_id
            expanded.append(d2)
    if not expanded:
        raise ValueError("--center=each_sink: none of the requested snapshots contain sink particles")
    return expanded


def parse_inputs_to_jobparams(input):  # parse input parameters to generate a list of job parameters
    arguments = input
    filenames = natsorted(arguments["<files>"])
    np_render = int(arguments["--np_render"])
    n_interp = int(arguments["--interp_fac"])
    tasks = _split_tasks(arguments["--tasks"])
    N_tasks = len(tasks)
    direction = arguments["--dir"]
    if arguments["--no_overwrite"]:
        overwrite = False
    else:
        overwrite = True
    equal_frame_times = arguments["--equal_frame_times"]

    if "," in arguments["--SHO_RGB_norm"]:  # normalization by channel
        SHO_RGB_norm = np.array([float(c) for c in arguments["--SHO_RGB_norm"].split(",")])
    else:  # same normalization constant for each channel
        SHO_RGB_norm = float(arguments["--SHO_RGB_norm"])

    for limarg in ("--limits", "--v_limits"):
        if arguments[limarg]:
            lim = [float(c) for c in arguments[limarg].split(",")]
            if len(lim) != 2 or not lim[1] > lim[0]:
                raise SystemExit(
                    f"{limarg}={arguments[limarg]}: need min,max with max > min"
                )
    if arguments["--limits"]:
        limits = np.array([float(c) for c in arguments["--limits"].split(",")])

    # parameters that every single task will have in common
    common_params = {i.replace("--", ""): input[i] for i in input}
    for k in list(common_params):
        if k.startswith("<"):
            del common_params[k]
    for c, i in common_params.items():
        if not isinstance(i, str):
            continue
        if "," in i and c not in ("tasks", "narrowband_lines"):
            common_params[c] = np.array([float(k) for k in i.split(",")])
        elif i.replace(".", "").replace("e", "").isnumeric() or i == "inf":
            common_params[c] = float(i)

    common_params.update(
        {
            "res": int(input["--res"]),
            "limits": (limits if arguments["--limits"] else None),
            "no_timestamp": input["--no_timestamp"],
            "threads": np_render,
            "outputfolder": input["--outputfolder"],
            "SHO_RGB_norm": SHO_RGB_norm,
            "cool_cmap": input["--cool_cmap"],
            "center": input["--center"],
            "sparse_snaps": input["--sparse_snaps"],
            "backend": input["--backend"],
            "overwrite": overwrite,
            "id_mask": input["--id_mask"],
            "no_stars": input["--no_stars"],
            "no_colorbar": input["--no_colorbar"],
            "gpu": input["--gpu"],
        }
    )

    # Unit overrides — injected into snapshot headers at load time
    unit_overrides = {}
    if input["--unit_length"]:
        unit_overrides["UnitLength_In_CGS"] = float(input["--unit_length"])
    if input["--unit_mass"]:
        unit_overrides["UnitMass_In_CGS"] = float(input["--unit_mass"])
    if input["--unit_velocity"]:
        unit_overrides["UnitVelocity_In_CGS"] = float(input["--unit_velocity"])
    if input["--unit_B"]:
        unit_overrides["UnitB_In_Gauss"] = float(input["--unit_B"])
    common_params["_unit_overrides"] = unit_overrides

    common_params["pan"] = float(input["--pan"])
    common_params["tilt"] = float(input["--tilt"])

    _dir_sign = -1.0 if direction.startswith("-") else 1.0
    _dir_axis = direction.lstrip("+-")
    if _dir_axis == "x":
        common_params["camera_dir"] = np.array([_dir_sign, 0, 0])
        common_params["camera_up"] = np.array([0, 0, 1.0])
    elif _dir_axis == "y":
        common_params["camera_dir"] = np.array([0, _dir_sign, 0])
        common_params["camera_up"] = np.array([0, 0, 1.0])
    elif _dir_axis == "z" and direction[0] in "+-":
        common_params["camera_dir"] = np.array([0, 0, _dir_sign])

    if input["--rmax"] is None:
        common_params["rmax"] = None
    else:
        common_params["rmax"] = float(input["--rmax"])

    print(input["<files>"])
    snaptime_dict = get_snapshot_time_dict(input["<files>"])  # get times of snapshots
    snaptime_dict_inv = {v: k for v, k in zip(snaptime_dict.values(), snaptime_dict.keys())}
    snaptimes_orig = np.array(natsorted([snaptime_dict[snapnum_from_path(s)] for s in input["<files>"]]))

    target_time = input["--target_time"]
    if target_time is not None:
        # Single image at a specific simulation time
        target_time = float(target_time)
        # Find the bounding snapshot index for labeling
        idx = np.searchsorted(snaptimes_orig, target_time, side="right")
        idx = np.clip(idx, 0, len(snaptimes_orig) - 1)
        snapnum = snaptime_dict_inv[snaptimes_orig[idx]]
        d = common_params.copy()
        d["Time"] = target_time
        d["index"] = round(target_time / max(snaptimes_orig[1] - snaptimes_orig[0], 1e-30))
        d["_snapshot_file"] = filenames[min(idx, len(filenames) - 1)]
        p = [d]
    else:
        N_params = len(filenames) + (n_interp - 1) * (len(filenames) - 1)
        if n_interp > 1:  # get times of frames if we're doing an interpolated movie
            frametimes = np.interp(
                np.arange(N_params) / (N_params - 1), np.linspace(0, 1, len(snaptimes_orig)), snaptimes_orig
            )
        else:
            frametimes = snaptimes_orig

        if equal_frame_times:
            frametimes = np.linspace(frametimes.min(), frametimes.max(), N_params)

        p = []
        for i in range(N_params):
            d = common_params.copy()
            d["Time"] = frametimes[i]
            snapnum = snaptime_dict_inv[snaptimes_orig[i // n_interp]]
            d["index"] = snapnum * 10 + i % n_interp
            d["_snapshot_file"] = filenames[i // n_interp]
            p.append(d.copy())

            if i % n_interp == 0 and (input["--freeze_rotation"] is not None):
                num_rotation_frames = 720
                if snapnum in [int(f) for f in input["--freeze_rotation"].split(",")]:  # add a rotation freeze
                    for k in range(1, num_rotation_frames):  # do a pan, skip k=0 (duplicate of original)
                        d = p[-1].copy()
                        d["index"] = snapnum * 10 + i % n_interp
                        d["pan"] = k * 360 / num_rotation_frames
                        d["tilt"] = 10 * np.sin(2 * np.pi * k / num_rotation_frames)  # add a bit of tilt for 3D look
                        p.append(d)

    if str(arguments["--center"]).lower() == EACH_SINK:
        p = _expand_each_sink(p)

    params = [[d.copy() for d in p] for _ in range(N_tasks)]  # independent copy per task
    return params


def _compute_global_limits(task_type, task_params_list, skip=()):
    """Global +/-3 sigma color limits for a task, from the maps this run cached.

    Returns {param name: (lo, hi)} covering every color-limit param the task uses
    (e.g. both "limits" and "v_limits" for CoolMap), skipping any the user set.

    The tasks are re-instantiated to get their cache filenames, which are hashed
    from the params that affect the maps - globbing the cache directory instead
    would also pick up maps left over from runs at a different rmax, center, etc.
    Instantiating with overwrite=False stops each task at the "already rendered"
    check, so no map data is loaded here.
    """
    with contextlib.redirect_stdout(io.StringIO()):  # muffle per-frame chatter
        instances = [task_type({**p, "overwrite": False}) for p in task_params_list]
    if not instances:
        return {}

    limits = {}
    for limit_param, map_name in instances[0].color_limit_maps.items():
        if limit_param in skip:
            continue
        files = [t.map_files[map_name] + ".npz" for t in instances if map_name in t.map_files]
        files = [f for f in files if os.path.isfile(f)]
        if not files:
            continue
        print(f"Computing global {limit_param} for {map_name} from {len(files)} cached maps...")
        # a generator, so only one map is held in memory at a time
        lo_hi = sigma_quantile_limits((np.load(f)[map_name] for f in files), log_scale="auto")
        print(f"Global {limit_param}: [{lo_hi[0]:.3g}, {lo_hi[1]:.3g}]")
        limits[limit_param] = np.array(lo_hi)
    return limits


def main(input):
    task_specs = _split_tasks(input["--tasks"])
    resolved = [_resolve_task(spec) for spec in task_specs]
    tasks = [r[0] for r in resolved]
    extra_params = [r[1] for r in resolved]
    movie_prefixes = [r[2] for r in resolved]

    nproc = int(input["--np"])
    np_render = int(input["--np_render"])
    params = parse_inputs_to_jobparams(input)
    snaps = natsorted(input["<files>"])
    outputfolder = input["--outputfolder"]

    # Inject per-task extra params (e.g. _render_mode, _field_expr for custom tasks)
    for i, ep in enumerate(extra_params):
        if ep:
            for p in params[i]:
                p.update(ep)

    # First pass: render maps (and images with per-frame limits)
    CrunchSnaps.DoTasksForSimulation(
        snaps, task_types=tasks, task_params=params, nproc=nproc, nthreads=np_render, id_mask=input["--id_mask"]
    )

    if input["--make_movie"]:
        # Re-render with one color scale for the whole sequence, per task, for
        # whichever limits the user didn't pin on the command line
        skip = tuple(k for k in ("limits", "v_limits") if input["--" + k] is not None)
        needs_rerender = False
        for i, task_type in enumerate(tasks):
            global_limits = _compute_global_limits(task_type, params[i], skip=skip)
            if not global_limits:
                continue
            needs_rerender = True
            for p in params[i]:
                p.update(global_limits)
                p["overwrite"] = True
        if needs_rerender:
            # Second pass: maps are cached, only images are re-rendered
            CrunchSnaps.DoTasksForSimulation(
                snaps, task_types=tasks, task_params=params,
                nproc=nproc, nthreads=np_render, id_mask=input["--id_mask"],
            )

        fps = int(input["--fps"])
        for i, prefix in enumerate(movie_prefixes):
            # one movie per filename tag (i.e. per sink for --center=each_sink),
            # since a bare prefix glob would sweep every tag into one movie
            tags = list(dict.fromkeys(q.get("filename_tag", "") for q in params[i]))
            for tag in tags:
                make_movie(outputfolder, prefix + ("_" + tag if tag else ""), fps)


_CLI_DEFAULTS = {
    # Options with [default: X] in the docstring: docopt gives string X.
    # Options with [default: None]: docopt gives the STRING "None".
    # Options with no default: docopt gives Python None.
    # Flags: docopt gives False.
    "--tasks":              "SigmaGas",
    "--rmax":               None,
    "--no_stars":           False,
    "--no_overwrite":       False,
    "--backend":            "matplotlib",
    "--id_mask":            None,
    "--dir":                "z",
    "--target_time":        None,
    "--limits":             None,
    "--v_limits":           None,
    "--SHO_RGB_norm":       "0.0",
    "--narrowband_lines":   "S2_6716+6731,Halpha,O3_5007",
    "--narrowband_colors":  "0.5,0.12,0.06,1,0.72,0.22,0,0.6,1",
    "--narrowband_contrast": "1,1.3,0.85",
    "--narrowband_stretch":  "0.1",
    "--camera_distance":    "inf",
    "--camera_up":          None,
    "--pan":                "0",
    "--tilt":               "0",
    "--freeze_rotation":    None,
    "--cmap":               "viridis",
    "--cool_cmap":          "magma",
    "--interp_fac":         "1",
    "--np":                 "1",
    "--np_render":          "-1",
    "--res":                "1024",
    "--center":             None,
    "--outputfolder":       ".",
    "--no_timestamp":       False,
    "--no_size_scale":      False,
    "--no_colorbar":        False,
    "--gpu":                "off",
    "--rescale_hsml":       "1",
    "--sparse_snaps":       False,
    "--equal_frame_times":  False,
    "--outflow_only":       False,
    "--realstars":          False,
    "--realstars_lum_exp":  "1.0",
    "--realstars_max_lum":  "1.0e3",
    "--realstars_opacity":  "1.0",
    "--supersample":        "2",
    "--order":              "0",
    "--unit_length":        None,
    "--unit_mass":          None,
    "--unit_velocity":      None,
    "--unit_B":             None,
    "--make_movie":         False,
    "--fps":                "24",
    "<files>":              [],
    "<args>":               [],
}

# Map from Python kwarg name to CLI option name, only when they differ.
_KWARG_TO_CLI = {"direction": "dir"}


def run(files, tasks="SigmaGas", **kwargs):
    """Run SinkVis2 from Python, returning a matplotlib figure.

    Parameters mirror the CLI options (without the ``--`` prefix and with
    underscores instead of hyphens).  Sequence values such as
    ``limits=(1e-2, 1e3)`` are accepted wherever the CLI expects a
    comma-separated string.

    Parameters
    ----------
    files : str or list of str
        Path(s) to one or more GIZMO snapshot HDF5 files or multi-file
        ``snapdir_NNN`` directories, or a path to a directory containing
        snapshots.  If a directory is given, all ``*.hdf5`` files and
        ``snapdir_*`` directories in it are collected and sorted naturally.  A plain
        string is treated as a single file or directory; a list is rendered in
        order.
    tasks : str or list of str, optional
        Task name(s) to render.  May be a single string, a comma-separated
        string, or a list.  Built-in tasks: ``SigmaGas``, ``HubbleSHO``,
        ``CoolMap``.  Custom field tasks: ``Slice(expr)``,
        ``Projection(expr)``, ``SurfaceDensity(expr)``,
        ``ProjectedAverage(expr)``.  Defaults to ``"SigmaGas"``.
    **kwargs
        Any CLI option without the ``--`` prefix (``_`` instead of ``-``).
        Use ``direction`` for ``--dir`` (``dir`` is a Python built-in).
        Common options:

        res : int
            Pixel resolution (default 1024).
        rmax : float
            Half-width of the rendered region in simulation length units.
        center : None, str, or array-like
            ``None`` uses the box centre.  ``"densest"`` centres on the
            peak-density cell.  ``"massive"`` uses the most massive sink
            particle (``"massive=N"`` for the Nth most massive).
            ``"sink_ID=<id>"`` centres on one specific sink.
            ``"each_sink"`` renders one image per sink particle, so each
            snapshot contributes N figures (and N files from the CLI, tagged
            ``sink<ID>`` in the filename) instead of one.  A 3-element array
            sets an explicit ``[x, y, z]`` position.
        direction : str
            Projection or slice direction: ``"x"``, ``"y"``, ``"z"``,
            ``"+x"``, ``"-z"``, etc.  Defaults to ``"z"``.
        limits : str or sequence of two floats
            Colorbar range, e.g. ``(1e-2, 1e3)`` or ``"0.01,1000"``.
        no_stars : bool
            Hide sink particles (default ``False``).
        no_timestamp : bool
            Suppress the time annotation (default ``False``).
        cmap : str
            Colormap name (default ``"viridis"``).

    Returns
    -------
    matplotlib.figure.Figure
        When *files* is a single path and *tasks* names a single task.
    list of matplotlib.figure.Figure
        When multiple files are given (one Figure per file).
    list of list of matplotlib.figure.Figure
        When multiple tasks are given (outer index = task, inner = file).

    Examples
    --------
    Surface-density map of a single snapshot::

        from CrunchSnaps.sinkvis2 import run

        fig = run("snapshot_0010.hdf5", tasks="SigmaGas", rmax=50, res=512)
        fig.savefig("surface_density.png", dpi=150)

    Density slice centred on the peak-density cell::

        fig = run(
            "snapshot_2000.hdf5",
            tasks="Slice(Density)",
            res=512,
            rmax=10,
            center="densest",
            direction="z",
        )

    Temperature projection with explicit colorbar limits::

        fig = run(
            "snapshot_0050.hdf5",
            tasks="Projection(Temperature)",
            limits=(1e3, 1e7),
            no_timestamp=True,
        )
    """
    from CrunchSnaps.CrunchSnaps import GetSnapData

    if isinstance(files, str):
        files = [files]
    # Expand a single output directory (not a snapdir, which is one snapshot) to
    # all the snapshots it contains.
    if len(files) == 1 and os.path.isdir(files[0]) and not is_snapdir(files[0]):
        directory = files[0]
        files = natsorted(
            [os.path.join(directory, f) for f in os.listdir(directory) if f.endswith(".hdf5")]
            + [d for d in glob(os.path.join(directory, "snapdir_*")) if is_snapdir(d)]
        )
        if not files:
            raise ValueError(f"No .hdf5 files or snapdir_* directories found in '{directory}'")
    else:
        files = natsorted(normalize_snapshot_paths(files))

    arguments = dict(_CLI_DEFAULTS)
    arguments["<files>"] = files
    arguments["--tasks"] = tasks if isinstance(tasks, str) else ",".join(tasks)

    for k, v in kwargs.items():
        cli_key = f"--{_KWARG_TO_CLI.get(k, k)}"
        if cli_key not in arguments:
            raise ValueError(f"Unknown sinkvis2 option '{k}'")
        if v is None or isinstance(v, bool):
            arguments[cli_key] = v
        elif hasattr(v, "__iter__") and not isinstance(v, str):
            arguments[cli_key] = ",".join(str(x) for x in v)
        else:
            arguments[cli_key] = str(v)

    # Force matplotlib backend so all rendering branches use mpl paths,
    # and set _return_figure so SaveImage returns the fig instead of saving.
    arguments["--backend"] = "matplotlib"

    task_specs = _split_tasks(arguments["--tasks"])
    resolved = [_resolve_task(spec) for spec in task_specs]
    task_classes = [r[0] for r in resolved]
    extra_params_list = [r[1] for r in resolved]

    params = parse_inputs_to_jobparams(arguments)  # [task_idx][frame_idx]

    for i, ep in enumerate(extra_params_list):
        if ep:
            for p in params[i]:
                p.update(ep)

    # Determine required snapshot fields from all tasks (frame-0 params).
    required = set()
    for i, task_cls in enumerate(task_classes):
        t = task_cls(params[i][0])
        required.update(t.GetRequiredSnapdata())
    required = list(required)

    import matplotlib.pyplot as plt

    single = len(task_classes) == 1 and len(files) == 1 and len(params[0]) == 1
    figs = [[] for _ in task_classes]
    for frame_idx, snap_file in enumerate(files):
        snapdata = GetSnapData(snap_file, required, 0)
        snapdata = {k: v for k, v in snapdata.items() if v is not None}

        for task_idx, task_cls in enumerate(task_classes):
            # normally one set of params per file, but --center=each_sink gives
            # several per file (one per sink), so select on the source snapshot
            frame_params = [q for q in params[task_idx] if q.get("_snapshot_file") == snap_file]
            if not frame_params:
                frame_params = [params[task_idx][min(frame_idx, len(params[task_idx]) - 1)]]
            for frame_param in frame_params:
                p = frame_param.copy()
                p["_return_figure"] = True
                task = task_cls(p)
                fig = task.DoTask(snapdata)
                # For multi-snapshot runs, detach each figure from pyplot's figure
                # manager as soon as it's captured. This prevents %matplotlib inline
                # from auto-displaying mid-loop and avoids figure accumulation.
                # The Figure objects remain fully functional (savefig, display, etc.).
                if not single and fig is not None:
                    plt.close(fig)
                figs[task_idx].append(fig)

    if single:
        return figs[0][0]
    if len(task_classes) == 1:
        return figs[0]
    return figs


def main_cli():
    # The CLI always renders to files headlessly, so force the non-interactive
    # Agg backend before anything imports pyplot. Otherwise matplotlib tries to
    # open an interactive window (e.g. Tk) and crashes on headless login nodes.
    import matplotlib
    matplotlib.use("Agg")
    arguments = docopt(__doc__)
    # Split positional args into snapshot files and task specs
    positional = arguments["<args>"]
    is_snap = lambda a: a.endswith(".hdf5") or is_snapdir(a)
    files = normalize_snapshot_paths([a for a in positional if is_snap(a)])
    pos_tasks = [a for a in positional if not is_snap(a)]
    arguments["<files>"] = files
    if pos_tasks:
        arguments["--tasks"] = ",".join(pos_tasks)
    elif not arguments["--tasks"]:
        arguments["--tasks"] = "SigmaGas"
    main(arguments)


if __name__ == "__main__":
    main_cli()
