# Umbilics and half-integer disclinations in a homeotropic nematic cell: simulated textures

Movie S1 of the Supplemental Material of the manuscript *Fusion of half-integer disclinations into umbilics and
annihilation kinetics in homeotropic nematic cells with negative dielectric anisotropy: A Monte Carlo study*.

**Watch the movie in the browser:** https://rodolphotex-dot.github.io/nematic-umbilics-movies/

![Preview](previews/movie_S1.gif)

The preview above is a reduced GIF; the full-resolution file is [`movies/movie_S1.mp4`](movies/movie_S1.mp4)
(H.264, 1028 × 1124 pixels, 20 s, 8.4 MB; download with "View raw").

Homeotropic nematic cell with negative dielectric anisotropy under a field normal to the plates.
Gruhn–Hess–Romano–Luckhurst lattice model, K11 : K22 : K33 = 7 : 4.4 : 9.7, 1024 × 1024 sites with periodic
boundaries in x and y, N_z = 8 layers between fixed homeotropic plates, T/T_NI = 0.068, Metropolis Monte Carlo.
Each frame is the intensity between crossed polarizers integrated through the cell, and one frame is shown every
100 MCC\*, from 100 to 5 × 10^4 MCC\*.

| | random initial state | homeotropic initial state |
|---|---|---|
| e/e_c = 1.6 | top left | top right |
| e/e_c = 2.2 | bottom left | bottom right |

At e/e_c = 1.6, the walls and the half-integer disclinations (two brushes) of the random sample disappear, and both
samples end with umbilics (four brushes). At 2.2, the random sample keeps its walls and half-integer disclinations up
to the end of the run, while the homeotropic one contains only umbilics. The gray scale of each panel goes from zero
to the 99.8th percentile of the intensity in the last three quarters of the run.

![Last frame](previews/movie_S1_last_frame.png)

## How the movie was made

The frames are drawn with `code/video_texturas.py` (Python 3, numpy, Pillow and ffmpeg) from the textures written
by the simulation code during the runs; the usage is in the header of the script.
