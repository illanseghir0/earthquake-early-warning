# Earthquake detection, localization and impact from seismic recordings

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=illanseghir0/earthquake-early-warning&file=main.m)

The building blocks of an earthquake early-warning system, applied to real accelerometer recordings from 28 Japanese stations of the **7 April 2011 Miyagi earthquake** (magnitude 7.2, 66 km deep):
1. **detect** the P-wave at each station (STA/LTA);
2. **locate** the hypocenter from the arrival times (damped Gauss-Newton);
3. **estimate the impact**: shaking intensity on the Japanese JMA scale at each station, and the local magnitude M_L.

Solo project for the digital signal processing course (TS114), ENSEIRB-MATMECA, 1st year (spring 2025).

The button above opens the project in MATLAB Online, free with a MathWorks account. Press *Run* on `main.m` (a few seconds).
The script downloads the course data from the [public course page](https://rtajan.github.io/ts114/) at first run. Only base MATLAB is needed: no toolbox.

## Results

| | Estimated | Ground truth |
|---|---|---|
| Latitude | 38.22° N | 38.20° N |
| Longitude | 141.94° E | 141.92° E |
| Depth | 63.9 km | 66 km |
| Origin time | 3.41 s | 3.4 s |
| Local magnitude M_L | 7.32 | 7.2 |

The epicenter lands about 3 km from the reference position, from P-wave arrival times alone.

![JMA intensity map](figures/intensity_map.png)

The star is the estimated epicenter, offshore. Stations are colored by JMA intensity: up to 6.2 ("6 Upper": impossible to stand). The highest values are on the coast closest to the epicenter.

### 1. P-wave detection

P-waves (compression) arrive first and shake mostly vertically. S-waves arrive later, are stronger and shake mostly horizontally:

![Seismogram of station 5](figures/seismogram.png)

The detector compares the signal energy over the next 1 s (STA) with the energy over the previous 5 s (LTA). It triggers when the ratio exceeds 2.5.
The spectrogram shows the same difference in frequency: the P-wave onset carries energy up to 20 Hz, while the S-waves, about 20 s later, have most of their energy below 10 Hz:

![Spectrograms](figures/spectrogram.png)

### 2. Hypocenter localization

The model assumes that P-waves travel in straight lines at 7.3 km/s.
We look for the position and time (x, y, z, t) whose predicted arrival times best fit the measured ones, by damped Gauss-Newton: p ← p − α (JᵀJ)⁻¹ Jᵀ Φ(p).
The starting point and the damping α matter:

![Gauss-Newton convergence](figures/gauss_newton.png)

| Start | α = 0.01 | α = 0.1 |
|---|---|---|
| 146°E, 36°N, 10 km deep | converges | converges |
| 130°E, 25°N (far away) | converges (slowly) | diverges |
| 146°E, 36°N, 10 km *above* ground | converges to the mirror solution, 64 km above ground | same |
| Under the first station to trigger | converges | converges, and also with α = 0.99 |

All stations are at the surface, so a hypocenter at +64 km explains the arrival times exactly as well as one at −64 km. The final estimate starts under the first station to trigger, with α = 0.99.

### 3. Impact

- **JMA intensity**: each acceleration component is band-pass filtered with the official JMA filter, and the norm of the vector is taken. Then a₀ is the level exceeded for 0.3 s in total, and I = 2 log₁₀(a₀) + 0.94.
- **Local magnitude**:
  - the acceleration is integrated twice to get displacement, then high-pass filtered at 0.5 Hz;
  - its peak is used in the empirical formula of the course;
  - the result is averaged over the 25 stations within 200 km of the hypocenter.

## Code

| File | Content |
|---|---|
| `main.m` | The full pipeline, section by section, with every figure |
| `sta_lta.m` | P-wave detection by STA/LTA |
| `phi.m`, `Jphi.m`, `gauss_newton.m` | Residuals between modeled and measured arrival times, their Jacobian, damped Gauss-Newton |
| `stft.m` | Short-time Fourier transform (spectrogram) |
| `compute_JMA_intensity.m`, `compute_local_magnitude.m` | Intensity and magnitude |
| `get_data.m` | Downloads the recordings, the JMA filter and the map of Japan from the course page |

Code comments are in French.

## Changes since the graded version

A first-year project: rerunning it carefully revealed bugs, which are fixed here.
- **`phi.m`**: the hypocenter position was a column vector while station positions were rows. MATLAB broadcasting turned `x - x_s` into a 3×3 matrix, and its norm into a meaningless "distance". Localization could not work.
- **Clock offsets**: each station's clock offset (0 to 30 s) was ignored, which shifted arrival times by up to 30 s.
- **Gauss-Newton**:
  - the update used a regularized normal-equation solve that was badly conditioned (JᵀJ had rcond ≈ 10⁻¹⁴ in meters). It now uses `J \ Φ`, the same least-squares step computed by QR;
  - the projection is now centered on Japan instead of California.
- **Magnitude**:
  - it now uses the peak of the 3-component displacement, converted from cm to µm (×10⁴ instead of ×10⁶);
  - with the same hypocenter, the result moves from 9.0 to 7.3;
  - the hypocenter used is now the estimated one (it was hard-coded).
- **JMA intensity**: it now follows the official 0.3 s rule instead of the peak of a 1 s moving average (+0.1 to +0.5 depending on the station).
- **The script** now runs in one pass:
  - no `clear` between sections;
  - automatic data download;
  - no toolbox (Hamming window and Butterworth filter written out, same coefficients);
  - a map of intensities added.

Not implemented: the tsunami warning and the bonus question of the subject.
