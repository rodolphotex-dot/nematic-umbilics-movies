#!/usr/bin/env python3
"""Video of textures of several runs side by side, synchronised in MCC* (H.264 MP4, plays on GitHub).

Each panel is one run, drawn from its int_*.dat.gz (mode int) or mid_*.csv.gz frames (modes pom, dir). Times are
converted to MCC* = MCC (9/d)^2, d = nz_bulk + 1 (run_params.json), and every video frame shows, for each run, the
mid-layer frame closest to the same MCC*.

Modes (--mode):
  int  crossed polarisers integrated through the cell (int_*.dat.gz of scachiera_v2: Jones matrices over all layers,
       averaged over int_avg sweeps), grey scale with a fixed maximum per run (99.8th percentile over 12 frames of the last three quarters).
       McLics runs have no such files.
  pom  crossed polarisers (x, y) for the mid layer alone: I = sin^2(2 phi) (1 - n_z^2), phi = azimuth of n.
       It is not the intensity integrated through the cell (int_*.dat.gz of scachiera_v2, absent from McLics runs),
       but it shows the same Schlieren brushes: two for +-1/2, four for +-1.
  dir  director: hue = doubled azimuth 2 phi (n = -n), brightness = in-plane part (1 - n_z^2)^(1/2).

Usage (one panel per --run LABEL=FOLDER, filled row by row in --cols columns):
  python3 analise/video_texturas.py --cols 2 --out tex.mp4 \
      --run "N_z=8, random=.../S1_nz8_L1024_ale_r1.6_s0" --run "N_z=8, homeotropic=.../S1_nz8_L1024_hom_r1.6_s0" ...
"""
import argparse
import glob
import gzip
import json
import os
import re
import shutil
import subprocess
import tempfile

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont


def frames_of(run, prefix):
    par = json.load(open(os.path.join(run, 'run_params.json')))
    nz = par['nz_bulk']
    scale = (9.0 / (nz + 1)) ** 2
    files = sorted(glob.glob(os.path.join(run, f'{prefix}_*.gz')))
    sweeps = np.array([int(re.search(prefix + r'_(\d+)', f).group(1)) for f in files])
    return files, sweeps * scale, par['lx'], par['ly']


def read_int(path):
    return np.loadtxt(gzip.open(path, 'rt'), dtype=np.float32)


def int_vmax(files):
    idx = np.linspace(len(files) // 4, len(files) - 1, 12).astype(int)   # skip the noisy start
    return float(np.percentile(np.concatenate([read_int(files[k]).ravel() for k in idx]), 99.8))


def panel_int(I, vmax, down):
    img = np.clip(I / vmax, 0, 1)
    if down > 1:
        L0, L1 = img.shape[0] // down, img.shape[1] // down
        img = img[:L0 * down, :L1 * down].reshape(L0, down, L1, down).mean(axis=(1, 3))
    g = (img * 255).astype(np.uint8)[::-1]      # rows = y, drawn with y up
    return np.repeat(g[..., None], 3, axis=2)


def read_mid(path, lx, ly):
    d = pd.read_csv(path, compression='gzip')
    n = np.zeros((lx, ly, 3), dtype=np.float32)
    n[d['i'].values, d['j'].values] = d[['nx', 'ny', 'nz']].values
    return n


def panel(n, mode, down):
    nx, ny, nz = n[..., 0], n[..., 1], n[..., 2]
    inpl = np.clip(1.0 - nz * nz, 0, 1)
    phi = np.arctan2(ny, nx)
    if mode == 'pom':
        img = np.sin(2 * phi) ** 2 * inpl
        rgb = np.repeat(img[..., None], 3, axis=2)
    else:
        h = (2 * phi / (2 * np.pi)) % 1.0
        v = np.sqrt(inpl)
        rgb = hsv_to_rgb(h, np.ones_like(h), v)
    if down > 1:
        L0, L1 = rgb.shape[0] // down, rgb.shape[1] // down
        rgb = rgb[:L0 * down, :L1 * down].reshape(L0, down, L1, down, 3).mean(axis=(1, 3))
    # i is x (horizontal), j is y (vertical, up)
    return (np.clip(rgb, 0, 1) * 255).astype(np.uint8).transpose(1, 0, 2)[::-1]


def hsv_to_rgb(h, s, v):
    i = np.floor(h * 6).astype(int) % 6
    f = h * 6 - np.floor(h * 6)
    p, q, t = v * (1 - s), v * (1 - f * s), v * (1 - (1 - f) * s)
    r = np.choose(i, [v, q, p, p, t, v])
    g = np.choose(i, [t, v, v, q, p, p])
    b = np.choose(i, [p, p, t, v, v, q])
    return np.stack([r, g, b], axis=-1)


def font(size):
    for f in ('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf', '/usr/share/fonts/dejavu/DejaVuSans.ttf'):
        if os.path.exists(f):
            return ImageFont.truetype(f, size)
    return ImageFont.load_default()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', action='append', required=True, help='LABEL=FOLDER (repeat)')
    ap.add_argument('--cols', type=int, default=2)
    ap.add_argument('--mode', choices=['int', 'pom', 'dir'], default='int')
    ap.add_argument('--down', type=int, default=2, help='block average (pixels per lattice site^-1)')
    ap.add_argument('--tmin', type=float, default=100)
    ap.add_argument('--tmax', type=float, default=50000)
    ap.add_argument('--dt', type=float, default=100, help='MCC* between video frames')
    ap.add_argument('--fps', type=int, default=25)
    ap.add_argument('--crf', type=int, default=26)
    ap.add_argument('--title', default='')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    runs = []
    for s in a.run:
        lab, path = s.rsplit('=', 1)
        files, tstar, lx, ly = frames_of(path, 'int' if a.mode == 'int' else 'mid')
        vmax = int_vmax(files) if a.mode == 'int' else None
        runs.append((lab, path, files, tstar, lx, ly, vmax))
    times = np.arange(a.tmin, a.tmax + 0.5 * a.dt, a.dt)
    tmp = tempfile.mkdtemp(prefix='video_tex_')
    head, gap = 40, 4
    f_lab, f_head = font(18), font(22)
    last = {}   # per run: (frame index, image)
    try:
        for it, t in enumerate(times):
            tiles = []
            for lab, path, files, tstar, lx, ly, vmax in runs:
                k = int(np.argmin(np.abs(tstar - t)))
                if last.get(path, (None,))[0] != k:
                    img = (panel_int(read_int(files[k]), vmax, a.down) if a.mode == 'int'
                           else panel(read_mid(files[k], lx, ly), a.mode, a.down))
                    last[path] = (k, img)
                tiles.append((lab, last[path][1]))
            h, w = tiles[0][1].shape[:2]
            rows = (len(tiles) + a.cols - 1) // a.cols
            W = a.cols * w + (a.cols - 1) * gap
            H = head + rows * (h + 28) + (rows - 1) * gap
            W += W % 2
            H += H % 2
            canvas = Image.new('RGB', (W, H), (255, 255, 255))
            dr = ImageDraw.Draw(canvas)
            dr.text((10, 8), f'{a.title}   t = {t:,.0f} MCC*'.strip(), fill=(0, 0, 0), font=f_head)
            for m, (lab, img) in enumerate(tiles):
                r, c = divmod(m, a.cols)
                x0, y0 = c * (w + gap), head + r * (h + 28 + gap)
                dr.text((x0 + 4, y0 + 2), lab, fill=(0, 0, 0), font=f_lab)
                canvas.paste(Image.fromarray(img), (x0, y0 + 28))
            canvas.save(os.path.join(tmp, f'f{it:05d}.png'))
            if it % 50 == 0:
                print(f'frame {it}/{len(times)} (t = {t:.0f} MCC*)', flush=True)
        subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', str(a.fps), '-i', os.path.join(tmp, 'f%05d.png'),
                        '-c:v', 'libx264', '-preset', 'slow', '-crf', str(a.crf), '-pix_fmt', 'yuv420p',
                        '-movflags', '+faststart', '-threads', '1', a.out], check=True)
        # first and last frames as PNG previews
        shutil.copy(os.path.join(tmp, 'f00000.png'), os.path.splitext(a.out)[0] + '_inicio.png')
        shutil.copy(os.path.join(tmp, f'f{len(times) - 1:05d}.png'), os.path.splitext(a.out)[0] + '_fim.png')
        print(f'written {a.out} ({os.path.getsize(a.out) / 1e6:.1f} MB, {len(times)} frames, {len(times) / a.fps:.0f} s)')
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == '__main__':
    main()
