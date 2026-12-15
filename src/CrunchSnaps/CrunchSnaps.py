from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import contextlib
import multiprocessing
import os

from .snapshot_tasks import *
from .misc_functions import *
from natsort import natsorted
import h5py
import numpy as np

# Use forkserver to avoid unsafe fork-after-OpenMP-init (GNU OpenMP crashes on fork).
# Falls back to fork on systems where forkserver is unavailable.
try:
    _mp_context = multiprocessing.get_context("forkserver")
except ValueError:
    _mp_context = multiprocessing.get_context("fork")



def DoTasksForSimulation(
    snaps=[], task_types=[], task_params=[], interp_fac=1, nproc=1, nthreads=1, snaptime_dict=None, id_mask=None
):
    """
    Main CrunchSnaps routine, performs a list of tasks using (possibly interpolated) time series simulation data
    snaps - list of paths of simulation snapshots
    task_types - list of tasks to perform at each simulation time
    task_params - shape [N_tasks,N_params] list of dictionaries containing the parameters for each task - if only (N_tasks,) list is provided this will be broadcast
    """

    ####################################################################################################
    # do a bunch of default behaviors, broadcasting of input parameters, figure out the timeline, etc.
    ####################################################################################################
    if len(snaps) == 0 or len(task_types) == 0:
        return  # no work to do so just quit

    # Resolve nproc=-1 to use all available CPUs
    if nproc < 0:
        nproc = os.cpu_count() or 1

    # Resolve threads=-1 to an actual count: total cores / nproc
    if nthreads < 0:
        nthreads = max(1, (os.cpu_count() or 1) // nproc)

    snaps = natsorted(snaps)
    if snaptime_dict is None:
        snaptime_dict = get_snapshot_time_dict(snaps)

    snapnums = np.array([snapnum_from_path(s) for s in snaps])
    snaptimes = np.array([snaptime_dict[snapnum_from_path(s)] for s in snaps])
    snapdict = dict(zip(snaptimes, snaps))

    if (not task_params) or isinstance(
        task_params, dict
    ):  # if task_params is empty or a single dict that we must broadcast
        N_params = (
            len(snaps) * interp_fac
        )  # default to just doing a pass on snapshots with optional interpolation and default parameters
        if interp_fac > 1:
            params_times = np.interp(np.arange(N_params) / interp_fac, np.arange(N_params // interp_fac), snaptimes)
        else:
            params_times = snaptimes
        if not task_params:
            task_params = [
                [{"Time": params_times[i], "index": i, "threads": nthreads} for i in range(N_params)]
                for t in task_types
            ]  # need to generate params from scratch
        else:  # already have the dict of defaults; need to broadcast
            task_params_orig = task_params.copy()
            task_params = [[task_params_orig.copy() for i in range(N_params)] for t in task_types]
            [
                [
                    task_params[j][i].update({"Time": params_times[i], "index": i, "threads": nthreads})
                    for i in range(N_params)
                ]
                for j in range(len(task_types))
            ]  # add the other defaults
    else:
        N_params = len(task_params[0])
        # resolve threads=-1 in pre-built params
        for task_list in task_params:
            for p in task_list:
                if p.get("threads", 1) < 0:
                    p["threads"] = nthreads
    # note that params must be sorted by time!

    # Group frames into small batches that share the same bounding snapshot pair,
    # so each worker can reuse its snapshot buffer within a batch.
    frame_batches = []
    current_batch = []
    current_bounds = None
    for i in range(N_params):
        time_i = task_params[0][i]["Time"]
        bounds = _bounding_snaptimes(time_i, snaptimes)
        if bounds != current_bounds and current_batch:
            frame_batches.append(current_batch)
            current_batch = []
        current_bounds = bounds
        current_batch.append(i)
    if current_batch:
        frame_batches.append(current_batch)

    if nproc > 1:
        # Set thread limits in parent env so forkserver workers inherit them;
        # workers also call _limit_threads() themselves as a fallback
        _limit_threads(nthreads)
        worker_batches = _split_batches(frame_batches, N_params, nproc)

        # NOTE: deliberately not `with ProcessPoolExecutor(...) as pool`.  The context
        # manager's __exit__ calls shutdown(wait=True), which joins the executor's
        # QueueFeederThread.  Every future is submitted up front here and each work item
        # pickles the whole task_params list, so the call-queue pipe fills; if any worker
        # stops draining it (a killed/stopped/crashed worker, or a suspended job) the
        # feeder blocks forever in _send() and shutdown() never returns.  The process then
        # survives with all frames already written -- output complete, process immortal.
        # Observed in the wild as 19 SinkVis2 processes stuck for up to 19 h, holding
        # ~9 GB and ~1200 threads.  shutdown(wait=False, cancel_futures=True) drops the
        # queued items instead of waiting on them, so teardown cannot deadlock.
        pool = ProcessPoolExecutor(max_workers=nproc, mp_context=_mp_context)
        try:
            futures = {}
            for worker_id, batch in enumerate(worker_batches):
                chunk = (worker_id % nproc, np.array(batch), task_types, snaps, task_params, snapdict, snaptimes, snapnums)
                futures[pool.submit(DoParamsPass, chunk, id_mask=id_mask)] = batch
            for f in as_completed(futures):
                f.result()  # propagate exceptions
        except BaseException:
            # cancel_futures can't stop batches that are already running, and each
            # worker holds one big batch -- on Ctrl+C or a worker error the survivors
            # would keep rendering as orphans.  Kill them; frames are written via
            # _incomplete-then-rename, so a mid-write kill leaves no corrupt output.
            for p in list((pool._processes or {}).values()):
                p.kill()
            raise
        finally:
            pool.shutdown(wait=False, cancel_futures=True)
    else:
        chunk = (0, np.arange(N_params), task_types, snaps, task_params, snapdict, snaptimes, snapnums)
        DoParamsPass(chunk, id_mask=id_mask)


def make_movie(outputfolder, prefix, fps=24):
    """Stitch all frames matching prefix in outputfolder into an mp4 movie."""
    import subprocess
    from glob import glob

    frames = natsorted(glob(os.path.join(outputfolder, prefix + "_*.png")))
    # exclude incomplete files
    frames = [f for f in frames if "_incomplete" not in f]
    if len(frames) < 2:
        print(f"Skipping movie for {prefix}: only {len(frames)} frame(s) found")
        return

    # write a temporary file list for ffmpeg concat demuxer
    listfile = os.path.join(outputfolder, f".{prefix}_framelist.txt")
    with open(listfile, "w") as f:
        for frame in frames:
            f.write(f"file {os.path.abspath(frame)}\n")
            f.write(f"duration {1/fps}\n")

    movie_path = os.path.join(outputfolder, f"{prefix}.mp4")
    cmd = [
        "ffmpeg", "-y", "-f", "concat", "-safe", "0", "-i", listfile,
        "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2",
        "-c:v", "libx264",  "-pix_fmt", "yuv420p",
        "-r", str(fps),
        movie_path,
    ]
    print(f"Encoding {movie_path} from {len(frames)} frames at {fps} fps...")
    result = subprocess.run(cmd, capture_output=True, text=True)
    os.remove(listfile)
    if result.returncode != 0:
        print(f"ffmpeg error:\n{result.stderr}")
    else:
        print(f"Wrote {movie_path}")


def _split_batches(frame_batches, n_frames, nproc):
    """Split same-snapshot frame batches so no worker gets stuck with far more
    than its fair share of the run.

    Every piece of a split batch starts with an empty buffer and re-reads its
    snapshot(s), so only batches bigger than one worker's share are split — the
    re-read then amortizes over the chunk.  Without this, a freeze rotation
    (hundreds of frames at ONE snapshot time = one batch) pins a single worker
    for hours while the rest of the pool idles.
    """
    fair_share = max(1, int(np.ceil(n_frames / nproc)))
    worker_batches = []
    for batch in frame_batches:
        if len(batch) > fair_share:
            worker_batches.extend(np.array_split(batch, int(np.ceil(len(batch) / fair_share))))
        else:
            worker_batches.append(batch)
    return worker_batches


def _bounding_snaptimes(time, snaptimes):
    """Return the (t1, t2) bounding snapshot times needed to interpolate at a given time."""
    if len(snaptimes) >= 2:
        if np.any(snaptimes == time):
            # exact snapshot time: nothing to interpolate, so don't drag in a
            # neighbour.  Without this the final snapshot of a sequence falls to
            # the extrapolation branch below and reads snaptimes[-2] for nothing.
            t1 = t2 = time
        elif time < snaptimes.max():
            t1, t2 = (
                snaptimes[snaptimes <= time][-1],
                snaptimes[snaptimes >= time][0],
            )
        else:
            t1, t2 = snaptimes[-2:]
    else:
        t1 = t2 = snaptimes[0]
    return t1, t2


def _limit_threads(n):
    """Limit all threading backends to n threads. Must be called before any computation."""
    t = str(n)
    for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[var] = t
    # For Numba: use set_num_threads() to change the active count at runtime.
    # Do NOT set os.environ["NUMBA_NUM_THREADS"] — Numba's config reload checks
    # the env var against its launched pool size and raises RuntimeError on mismatch.
    try:
        from numba import set_num_threads
        set_num_threads(n)
    except (ImportError, RuntimeError):
        pass


def DoParamsPass(chunk, id_mask=None):
    (
        process_num,
        task_chunk_indices,
        task_types,
        _,
        task_params,
        snapdict,
        snaptimes,
        _,
    ) = chunk  # unpack chunk data
    N_task_types = len(task_types)

    # Limit threads in this worker before any computation
    nthreads = task_params[0][task_chunk_indices[0]].get("threads", 1)
    if nthreads > 0:
        _limit_threads(nthreads)

    snapdata_buffer = {}  # should store data from at most 2 snapshots
    prefetch_executor = ThreadPoolExecutor(max_workers=1)
    prefetch_futures = {}  # snap_time -> Future
    needs_id_sort = len(snaptimes) > 1  # only needed when interpolating between snapshots

    for i_idx, i in enumerate(task_chunk_indices):
        ######################### initialization  ############################################
        # initialize the task objects and figure out what data the tasks need
        task_instances = [
            task_types[n](task_params[n][i]) for n in range(N_task_types)
        ]  # instantiate a task object for each task to be done

        if np.all([t.TaskDone for t in task_instances]):
            continue
        time = task_params[0][i]["Time"]
        if task_params[0][i].get("sparse_snaps", False):
            if np.any(time == snaptimes):
                print("%d: Forcing interpolation for time %g" % (process_num, time))
                time += 1e-6 * np.ptp(
                    snaptimes
                )  # makes sure that time does not exactly match snapshot times, forcing the use of SnapInterpolate
        required_snapdata = set()
        for t in task_instances:
            fields = t.GetRequiredSnapdata()  # get the set of required fields, e.g. PartType0/Coordinates
            for f in fields:
                required_snapdata.add(f)
            for ptype in "PartType0", "PartType5":
                for f in fields:
                    if ptype in f:
                        required_snapdata.add(ptype + "/ParticleIDs")

        ############################ IO ######################################################
        # OK now we do file I/O if we don't find what we need in the buffer
        t1, t2 = _bounding_snaptimes(time, snaptimes)

        # collect any completed prefetch results before evicting
        for pt in list(prefetch_futures.keys()):
            if prefetch_futures[pt].done():
                snapdata_buffer[pt] = prefetch_futures.pop(pt).result()

        # do a pass to delete anything that will no longer be needed
        for k in list(snapdata_buffer.keys()):
            if k < min(t1, t2) or k > max(t1, t2):
                del snapdata_buffer[k]  # delete if not needed for interpolation (including old interpolants)
        # also cancel prefetches that are no longer relevant
        for pt in list(prefetch_futures.keys()):
            if pt < min(t1, t2) or pt > max(t1, t2):
                prefetch_futures.pop(pt)  # future will complete but result is discarded

        for t in (t1,) if t1 == t2 else (t1, t2):
            if t in snapdata_buffer:
                # check if buffered entry is missing fields we now need; reload if so
                missing = [k for k in required_snapdata if k not in snapdata_buffer[t]]
                if missing:
                    snapdata_buffer[t] = GetSnapData(snapdict[t], required_snapdata, process_num, id_mask, sort_by_id=needs_id_sort)
            elif t in prefetch_futures:
                # wait for the in-flight prefetch
                snapdata_buffer[t] = prefetch_futures.pop(t).result()
            else:
                snapdata_buffer[t] = GetSnapData(snapdict[t], required_snapdata, process_num, id_mask, sort_by_id=needs_id_sort)

        ##########################  interpolation #############################################
        # now get the particle data we need for this time, interpolating if needed
        # if we have a cached interpolated entry but it's missing fields, discard it
        if time in snapdata_buffer and time != t1 and time != t2:
            missing = [k for k in required_snapdata if k not in snapdata_buffer[time]]
            if missing:
                del snapdata_buffer[time]
        if time in snapdata_buffer.keys():  # if we have the data for this exact time in the buffer, no action needed
            print("%d: Data for time %g available in buffer ..." % (process_num, time))
            snapdata_for_thistime = snapdata_buffer[time]
        else:
            if t1 != t2:
                print(
                    "%d: Interpolating data for time %g from snapshots at times %g and %g ..."
                    % (process_num, time, t1, t2)
                )
                snapdata_for_thistime = SnapInterpolate(
                    time, t1, t2, snapdata_buffer,
                    sparse_snaps=task_params[0][i].get("sparse_snaps", False),
                )
            else:
                print(
                    "%d: Interpolating data is not possible for time %g, using data from snapshot at time %g ..."
                    % (process_num, time, t1)
                )
                snapdata_for_thistime = snapdata_buffer[t1]
            snapdata_buffer[time] = snapdata_for_thistime

        ################# prefetch next snapshot while we render #############################
        if i_idx + 1 < len(task_chunk_indices):
            next_i = task_chunk_indices[i_idx + 1]
            next_time = task_params[0][next_i]["Time"]
            next_t1, next_t2 = _bounding_snaptimes(next_time, snaptimes)
            for nt in (next_t1, next_t2):
                if nt not in snapdata_buffer and nt not in prefetch_futures:
                    prefetch_futures[nt] = prefetch_executor.submit(
                        GetSnapData, snapdict[nt], required_snapdata, process_num, id_mask, sort_by_id=needs_id_sort
                    )

        ################# task execution  ####################################################
        # strip None sentinels (fields that don't exist in the HDF5 file) before passing to tasks
        snapdata_for_thistime = {k: v for k, v in snapdata_for_thistime.items() if v is not None}
        # actually do the task - each method can optionally return data to be compiled in the pass through the snapshots
        data = [t.DoTask(snapdata_for_thistime) for t in task_instances]

    prefetch_executor.shutdown(wait=False)


def SnapInterpolate(t, t1, t2, snapdata_buffer, sparse_snaps=False):
    stuff_to_skip = [
        "Header",
        "PartType0/ParticleIDs",
        "PartType5/ParticleIDs",
        "PartType0/ParticleIDGenerationNumber",
        "PartType0/ParticleChildIDsNumber",
    ]  # stuff we throw away
    stuff_to_interp_log = [
        "PartType0/KernelMaxRadius",
        "PartType0/SmoothingLength",
        "PartType0/InternalEnergy",
        "PartType0/Pressure",
        "PartType0/SoundSpeed",
        "PartType0/Density",
        "PartType5/Masses",
        "PartType5/Sink_Mass",
        "PartType0/Masses",
        "PartType0/ElectronAbundance",
        "PartType0/HII",
        "PartType0/Temperature",
    ]  # interpolate logarithmically
    stuff_to_leave_as_is = (
        []
    )  # keep things unchanged but still include them in snapdata_buffer, used mostly for debugging
    stuff_to_keep_lowest = (
        []
    )  # keep the lowest value between snapshots, can be used to remove spikes that exist for only one snapshot that are hard to interpolate

    interpolated_data = snapdata_buffer[t1].copy()
    # one box-frame decision for the whole snapshot, as in GetSnapData
    boxsize = snapdata_buffer[t1]["Header"]["BoxSize"]
    box_frame = all(
        coords_in_box_frame(v, boxsize)
        for k, v in snapdata_buffer[t1].items()
        if "Coordinates" in k and v is not None
    )
    idx1, idx2 = {}, {}
    for ptype in "PartType0", "PartType5":
        ids1 = snapdata_buffer[t1].get(ptype + "/ParticleIDs")
        id1 = np.asarray(ids1) if ids1 is not None else np.empty(0, dtype=np.int64)
        ids2 = snapdata_buffer[t2].get(ptype + "/ParticleIDs")
        id2 = np.asarray(ids2) if ids2 is not None else np.empty(0, dtype=np.int64)
        # IDs are already sorted by GetSnapData (sort_by_id=True), so we use
        # searchsorted instead of intersect1d+isin+sort, which is ~5-10x faster
        # on the 20M+ element arrays typical for STARFORGE snapshots.
        # GetSnapData remaps duplicate IDs to -1 as a sentinel; we exclude
        # those from the intersection because there is no way to pair the
        # i-th -1 in id1 with the i-th -1 in id2 meaningfully (and if the
        # counts differ, the resulting masks select different cell counts
        # and the downstream f2 - f1 broadcast fails).
        if len(id1) and len(id2):
            pos = np.searchsorted(id2, id1)
            m1 = np.zeros(len(id1), dtype=bool)
            in_range = pos < len(id2)
            m1[in_range] = id2[pos[in_range]] == id1[in_range]
            m1 &= id1 != -1
            idx1[ptype] = m1
            pos = np.searchsorted(id1, id2)
            m2 = np.zeros(len(id2), dtype=bool)
            in_range = pos < len(id1)
            m2[in_range] = id1[pos[in_range]] == id2[in_range]
            m2 &= id2 != -1
            idx2[ptype] = m2
        else:
            idx1[ptype] = np.zeros(len(id1), dtype=bool)
            idx2[ptype] = np.zeros(len(id2), dtype=bool)

    for field in snapdata_buffer[t1].keys():
        if field in stuff_to_skip or field not in snapdata_buffer[t2]:
            continue
        if snapdata_buffer[t1][field] is None or snapdata_buffer[t2][field] is None:
            continue
        ptype = field.split("/")[0]
        if ptype not in idx1 or ptype not in idx2:
            continue
        f1, f2 = snapdata_buffer[t1][field][idx1[ptype]], snapdata_buffer[t2][field][idx2[ptype]]
        # Scalar weights — the per-cell broadcast was never actually customized
        # and a (24M, 3) float64 np.ones_like() costs ~555 MiB per field.
        wt1 = (t2 - t) / (t2 - t1)
        wt2 = 1.0 - wt1
        # f1, f2 are fresh allocations from boolean indexing, so safe to mutate in-place.
        if field in stuff_to_leave_as_is:
            interpolated_data[field] = f1
        elif field in stuff_to_keep_lowest:
            ind2 = np.abs(f1) > np.abs(f2)
            f1[ind2] = f2[ind2]
            interpolated_data[field] = f1
        else:
            if field in stuff_to_interp_log:
                positive = (f1 > 0) & (f2 > 0)
                # we interpolate linearily for cells where the value in either snapashots is non-positive, log for the rest
                if np.any(~positive):
                    f1 *= wt1
                    f2 *= wt2
                    f1 += f2  # f1 now holds the linear interpolant
                    # overwrite the positive-only entries with the log interpolant
                    p1, p2 = np.log(snapdata_buffer[t1][field][idx1[ptype]][positive]), np.log(snapdata_buffer[t2][field][idx2[ptype]][positive])
                    p1 *= wt1
                    p2 *= wt2
                    p1 += p2
                    np.exp(p1, out=p1)
                    f1[positive] = p1
                    interpolated_data[field] = f1
                else:
                    np.log(f1, out=f1)
                    np.log(f2, out=f2)
                    f1 *= wt1
                    f2 *= wt2
                    f1 += f2
                    np.exp(f1, out=f1)
                    interpolated_data[field] = f1
            else:  # interpolate everything else linearily
                if "Coordinates" in field:  # special behaviour to handle periodic BCs
                    dx = f2 - f1  # one full-size temp
                    dx = NearestImage(dx, boxsize)
                    dx *= wt2
                    dx += f1
                    if box_frame:
                        np.mod(dx, boxsize, out=dx)
                    interpolated_data[field] = dx
                else:
                    f1 *= wt1
                    f2 *= wt2
                    f1 += f2
                    interpolated_data[field] = f1

    return interpolated_data


def _field_fallback_name(field, F):
    """Check for legacy HDF5 field names when the current name is not found.

    Handles two naming transitions in GIZMO snapshots:
      - KernelMaxRadius (new) <-> SmoothingLength (old)
      - Sink* / Sink_* (new) <-> BH* / BH_* (old)
    Plus a last-resort Sink_Mass/BH_Mass -> Masses fallback for runs without
    sink accretion bookkeeping, where the particle mass is the sink mass.
    Returns the fallback field path if found, otherwise None.
    """
    ptype, fname = field.split("/", 1)

    # KernelMaxRadius <-> SmoothingLength
    if fname == "KernelMaxRadius":
        alt = ptype + "/SmoothingLength"
        if alt in F.keys():
            return alt
    elif fname == "SmoothingLength":
        alt = ptype + "/KernelMaxRadius"
        if alt in F.keys():
            return alt

    # Sink* <-> BH* (handles both Sink_Mass/BH_Mass and SinkRadius/BHRadius style)
    if fname.startswith("Sink"):
        alt = ptype + "/" + "BH" + fname[4:]
        if alt in F.keys():
            return alt
    elif fname.startswith("BH"):
        alt = ptype + "/" + "Sink" + fname[2:]
        if alt in F.keys():
            return alt

    if fname in ("Sink_Mass", "BH_Mass"):
        alt = ptype + "/Masses"
        if alt in F.keys():
            return alt

    return None


def _read_field_from_chunks(chunks, field):
    """Concatenate a field over the open files of a (possibly multi-file) snapshot.
    Chunks holding no particles of that type lack the group and are skipped.
    Returns None if no chunk has the field under any of its names."""
    parts = []
    for F in chunks:
        name = field if field in F else _field_fallback_name(field, F)
        if name is not None:
            parts.append(F[name][:])
    if not parts:
        return None
    return parts[0] if len(parts) == 1 else np.concatenate(parts)


def GetSnapData(snappath, required_snapdata, process_num, id_mask=None, sort_by_id=True):
    ptypes_toread = set()
    for s in required_snapdata:
        for i in range(6):
            if "PartType%d" % i in s:
                ptypes_toread.add("PartType%d" % i)

    wind_ids = np.array([1913298393, 1913298394])  # IDs unique to spawned wind cells
    snapdata = {}
    print("%d: opening " % (process_num), snappath)
    with contextlib.ExitStack() as stack:
        chunks = [stack.enter_context(h5py.File(f, "r")) for f in snapshot_files(snappath)]
        F = chunks[0]
        snapdata["Header"] = dict(F["Header"].attrs)
        header = snapdata["Header"]
        time = header["Time"]
        hubble = header["HubbleParam"] if "Redshift" in header else 1
        cosmological = is_cosmological(header)

        coord_fields = []
        for field in required_snapdata:
            data = _read_field_from_chunks(chunks, field)
            if data is None:
                snapdata[field] = None  # mark as unavailable so buffer doesn't reload
                continue
            if "ID" in field:
                snapdata[field] = np.int_(data)
            else:
                snapdata[field] = np.float32(data)

            if "Coordinates" in field:
                coord_fields.append(field)

            if cosmological:
                ascale = time
                if "Coordinates" in field or "KernelMaxRadius" in field or "SmoothingLength" in field:
                    snapdata[field] *= ascale / hubble
                if "Mass" in field:
                    snapdata[field] /= hubble
                if "Velocities" in field:
                    snapdata[field] *= ascale**0.5
                if "Density" in field or "Pressure" in field:
                    snapdata[field] *= 1 / hubble / (ascale / hubble) ** 3

        # Only wrap coordinates that actually live in the [0,BoxSize) box frame:
        # non-periodic runs are usually centered on the origin, and wrapping those
        # would scatter the domain across the corners of the box.  The decision is
        # made once for the whole snapshot so that every particle type stays in the
        # same frame - a single sink near the origin would otherwise be wrapped
        # away from the gas it sits in.
        if coord_fields:
            boxsize = header["BoxSize"]
            if cosmological:
                boxsize *= time / hubble
            if all(coords_in_box_frame(snapdata[f], boxsize) for f in coord_fields):
                for f in coord_fields:
                    np.mod(snapdata[f], boxsize, out=snapdata[f])

    if sort_by_id:
        id_order = {}  # have to pre-sort everything by ID and fix the IDs of the wind particles
        for ptype in ptypes_toread:
            if snapdata.get(ptype + "/ParticleIDs") is None:
                continue
            ids = snapdata[ptype + "/ParticleIDs"]
            if (
                ptype == "PartType0" and snapdata.get("PartType0/ParticleChildIDsNumber") is not None
            ):  # if we have to worry about wind IDs and splitting
                child_ids = snapdata["PartType0/ParticleChildIDsNumber"]
                wind_idx1 = np.isin(ids, wind_ids)
                ids[np.invert(wind_idx1)] = ((child_ids << 32) + ids)[np.invert(wind_idx1)]
                if np.any(wind_idx1):
                    progenitor_ids = snapdata["PartType0/ParticleIDGenerationNumber"][wind_idx1]
                    child_ids = child_ids[wind_idx1]
                    wind_particle_ids = -(
                        (progenitor_ids << 16) + child_ids
                    )  # bit-shift the progenitor ID outside the plausible range for particle count, then add child ids to get a unique new id
                    ids[wind_idx1] = wind_particle_ids

            unique, counts = np.unique(ids, return_counts=True)
            doubles = unique[counts > 1]
            ids[np.isin(ids, doubles)] = -1

            id_order[ptype] = ids.argsort()

        for field in snapdata.keys():
            if field == "Header" or snapdata[field] is None:
                continue
            ptype = field.split("/")[0]
            if ptype in id_order and len(snapdata[field]):
                snapdata[field] = np.take(snapdata[field], id_order[ptype], axis=0)

    # lastly if we have a particle mask, zero out the masked-out entries

    if id_mask:
        mask_ids = np.load(id_mask)
        mask_ids = mask_ids.clip(0, wind_ids.min())

        for field in snapdata.keys():
            if field == "Header" or "ParticleIDs" in field or snapdata[field] is None:
                continue
            ptype = field.split("/")[0]
            index_tokeep = np.isin(snapdata[ptype + "/ParticleIDs"], mask_ids)
            if snapdata[field].shape[0] > 0:
                snapdata[field] = snapdata[field][index_tokeep]
        for field in snapdata.keys():
            if "ParticleIDs" in field and snapdata[field] is not None:
                snapdata[field] = snapdata[field][np.isin(snapdata[field], mask_ids)]

    return snapdata
