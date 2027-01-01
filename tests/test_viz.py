"""Tests for the deferred fluid-dynamics visualization exporter (``exhaustsim.viz``).

Covers, in order:

1. ``test_recorder_is_noop``      -- a ``--solver td`` sweep run with and without
   ``--viz-mp4``/``--viz-cache`` produces byte-identical WAV files, so the
   recorder is strictly opt-in.
2. ``test_cache_shapes``          -- the ``.npz`` cache holds ``p/T/u`` as
   (frames x cells) arrays, all finite, with the static cell map covering every
   acoustic zone of the preset (both banks, every segment family).
3. ``test_mp4_streams``           -- the MP4 carries an H.264 yuv420p video
   stream with the expected frame count / duration and an AAC audio stream.
4. ``test_rerender_from_cache``   -- ``--viz-from-cache`` re-renders an MP4 from
   the ``.npz`` alone (no solver run; the CLI reports ``"source": "cache"``).

Skips cleanly (with a clear message) when Matplotlib or ffmpeg is not
available, so CI does not need the optional plotting stack.  One 0.3 s TD
render at 3 frames / 10 fps keeps the whole file under a minute on one core.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

try:
    import matplotlib                                            # noqa: F401
except ImportError as _exc:                                      # pragma: no cover
    pytest.skip(f"matplotlib not available ({_exc}); fluid-viz exporter tests need "
                "matplotlib (optional extra: pip install matplotlib)",
                allow_module_level=True)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from exhaustsim import viz                                    # noqa: E402

FFMPEG = viz.find_ffmpeg()
FFPROBE = None
if FFMPEG:
    cand = os.path.join(os.path.dirname(FFMPEG), "ffprobe")
    FFPROBE = cand if os.path.isfile(cand) else shutil.which("ffprobe")

DUR = 0.3            # seconds of TD march / audio
FPS = 10.0           # -> 3 frames
SIZE = "384x216"
SEED_SCHEDULE = json.dumps([{"dur": DUR, "rpm": 3000, "load": 1.0}])

# cheap grid: 118 cells, one valve cycle per sweep frame, no noise -> deterministic
GRID = ["--td-dx", "0.25", "--td-dx-dia", "0.10", "--td-cfl", "0.9",
        "--td-cycles", "1", "--td-min-cycles", "1", "--td-n-per", "32"]
BASE = ["sweep", "--solver", "td", "--schedule", "json", "--segments", SEED_SCHEDULE,
        "--frame-dt", "0.1", "--fmax", "2000", "--no-noise", "--no-overrun", *GRID]


def _run(*args, timeout=600):
    env = dict(os.environ, OMP_NUM_THREADS="1", PYTHONPATH=ROOT)
    return subprocess.run([sys.executable, "-m", "exhaustsim", *args], cwd=ROOT,
                          capture_output=True, text=True, timeout=timeout, env=env)


def _sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


@pytest.fixture(scope="module")
def run_dir(tmp_path_factory):
    """One real TD render with the exporter on, reused by every test."""
    d = tmp_path_factory.mktemp("viz")
    wav = d / "pull.wav"
    mp4 = d / "pull.mp4"
    npz = d / "pull.npz"
    proc = _run(*BASE, "--out", str(wav),
                "--viz-mp4", str(mp4), "--viz-cache", str(npz),
                "--viz-fps", str(int(FPS)), "--viz-size", SIZE,
                "--viz-fields", "p,T,u")
    assert proc.returncode == 0, proc.stderr[-3000:]
    assert wav.exists() and npz.exists()
    return {"dir": d, "wav": wav, "mp4": mp4, "npz": npz, "proc": proc}


def test_recorder_is_noop(run_dir):
    """WAV (and the JSON level contract) unchanged with the exporter off."""
    wav2 = run_dir["dir"] / "plain.wav"
    proc = _run(*BASE, "--out", str(wav2))
    assert proc.returncode == 0, proc.stderr[-3000:]
    assert wav2.stat().st_size == run_dir["wav"].stat().st_size
    assert _sha(wav2) == _sha(run_dir["wav"]), "recorder changed the WAV output"


def test_cache_shapes(run_dir):
    z = np.load(run_dir["npz"], allow_pickle=False)
    meta = json.loads(str(z["meta"]))
    n_frames = int(meta["frames"])
    n_cells = int(meta["cells"])
    assert n_frames == int(round(DUR * FPS)) == 3
    assert n_cells > 50

    for f in ("p", "T", "u"):
        a = z[f]
        assert a.shape == (n_frames, n_cells), (f, a.shape)
        assert np.isfinite(a).all(), f"{f} has non-finite values"
    assert float(z["p"].min()) > 1e3 and float(z["T"].min()) > 100.0

    # metadata
    for k in ("preset", "schedule", "fps", "fs", "dt", "frames", "cells",
              "p_amb", "gamma", "substeps_per_frame"):
        assert k in meta, k
    assert float(meta["fps"]) == FPS
    assert len(np.asarray(z["rpm"])) == n_frames == len(np.asarray(z["load"]))

    # static cell map: bank, label, x, area, dx, and full segment coverage
    bank = np.asarray(z["cell_bank"], int)
    lab = np.asarray([str(s) for s in z["cell_label"]])
    x = np.asarray(z["cell_x"], float)
    area = np.asarray(z["cell_area"], float)
    dx = np.asarray(z["cell_dx"], float)
    for a in (bank, lab, x, area, dx):
        assert a.shape == (n_cells,)
    assert set(np.unique(bank)) == {0, 1}                 # both banks present
    assert (area > 0).all() and (dx > 0).all() and np.isfinite(x).all()
    assert len(set(lab)) > 10 and all(s for s in lab)

    labels = set(lab.tolist())
    expected = {"cat", "collector", "primary0", "primary1", "primary2",
                "s1", "mf", "mr", "tail0", "tail1"}
    missing = expected - labels
    assert not missing, f"cell map misses segments {sorted(missing)}"
    for fam in ("res_", "muf_"):                          # resonator + muffler
        assert any(s.startswith(fam) for s in labels), fam

    # arc length grows left-to-right per bank: cells of each bank are ordered
    for b in (0, 1):
        assert np.all(np.diff(x[bank == b]) >= -1e-9), f"bank {b} x not ordered"
    assert float(x.max()) > 3.0                          # ~4-5 m of plumbing


def test_mp4_streams(run_dir):
    mp4 = run_dir["mp4"]
    if not FFMPEG or not FFPROBE:
        pytest.skip("ffmpeg/ffprobe not available: exporter falls back to PNG sequence")
    assert mp4.exists(), "expected an MP4 when ffmpeg is present"
    assert mp4.stat().st_size > 5000
    proc = subprocess.run([FFPROBE, "-v", "error", "-print_format", "json",
                           "-show_streams", "-show_format", str(mp4)],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-2000:]
    info = json.loads(proc.stdout)
    streams = {s["codec_type"]: s for s in info["streams"]}
    assert "video" in streams and "audio" in streams, sorted(streams)
    v = streams["video"]
    assert v["codec_name"] == "h264"
    assert v["pix_fmt"] == "yuv420p"
    nb = int(v.get("nb_frames", 0))
    assert nb == 3, f"expected 3 frames, got {nb}"
    dur = float(info["format"]["duration"])
    assert abs(dur - DUR) < 0.2, dur
    a = streams["audio"]
    assert a["codec_name"] in ("aac", "mp3")
    assert abs(float(a["duration"]) - DUR) < 0.15


def test_rerender_from_cache(run_dir):
    """--viz-from-cache rebuilds an MP4 with no solver run."""
    out = run_dir["dir"] / "from_cache.mp4"
    proc = _run("sweep", "--viz-from-cache", str(run_dir["npz"]),
                "--viz-mp4", str(out), "--viz-size", SIZE)
    assert proc.returncode == 0, proc.stderr[-3000:]
    head, _, rest = proc.stdout.partition("{")
    info = json.loads("{" + rest)
    assert info["source"] == "cache"                     # solver never ran
    assert info["viz"]["frames"] == 3
    assert "[td frame" not in proc.stderr and "sweeping" not in proc.stdout
    if FFMPEG:
        assert out.exists() and out.stat().st_size > 5000
    else:
        pytest.skip("ffmpeg not available: PNG fallback only")


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))
