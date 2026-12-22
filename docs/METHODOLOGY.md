# Methodology

Symbols: $c$ speed of light, $\lambda = c/f_c$, $S$ chirp slope, $T_c$ chirp period, $N_{tx}$ transmitters, $r$ range, $v$ radial
velocity (positive when moving away), $\theta$ azimuth from boresight (positive to the right).

## Signal model

Mixing the echo with the transmitted chirp gives a tone whose frequency is proportional to the delay $\tau = 2r/c$:

$$f_b = S\tau = \frac{2 S r}{c}, \qquad \Delta r = \frac{c}{2 S T_{adc}}, \qquad r_{max} = \frac{f_s\, c}{2 S}.$$

$T_{adc}$ is the sampled part of the chirp. From one chirp of a transmitter to its next, the path changes by $2 v N_{tx} T_c$, so the phase
advances by $4\pi v N_{tx} T_c/\lambda$:

$$v_{max} = \pm\frac{\lambda}{4 N_{tx} T_c}, \qquad \Delta v = \frac{\lambda}{2 N_c N_{tx} T_c}.$$

Virtual element $n$ of the uniform array with spacing $\lambda/2$ adds the phase $\pi n \sin\theta$.

**TDM correction.** Transmitter $k$ sends $k T_c$ later, which adds $\phi_k = 4\pi v k T_c/\lambda$. It looks like an angle, so it is removed with the
measured Doppler of each detection before the angle FFT. For the measured sensor the step is 11.1° of phase per m/s.

**Assumptions.** Point scatterers, constant velocity inside a frame, far field, no mutual coupling, and no range migration.

## Moving-target indication and what it costs

The mean over slow time is subtracted per range bin and channel. It removes static clutter, and also every object without radial
movement. Points slower than half a Doppler bin (synthetic) or 0.13 m/s (measured) are not clustered either.
Parked and waiting road users are therefore not part of the tracker's job. The evaluation reports them separately.

**Slow background** (`background_time`, optional). Instead of the mean of one frame, an exponential average over many frames is subtracted from the
range spectrum of every chirp and channel: $B_k = (1-a)B_{k-1} + a X_k$ with $a = 1-e^{-T/\tau}$ and $\tau = 10\,$s. In the first seconds it is the plain mean of all frames so far. A person who stops stays visible for some
seconds, and the tracker keeps the track. Two conditions: the radar does not move, and its phase is stable from frame to frame. A phase step
$\varepsilon$ leaves the share $|e^{j\varepsilon}-1| \approx \varepsilon$ of every wall echo, which is −21 dB for 5°. That is enough for false detections of strong walls.

## CFAR thresholds

A cell with noise only is exponentially distributed after square-law detection. For the mean of $N$ training cells,

$$P_{fa} = \left(1 + \frac{\alpha}{N}\right)^{-N} \;\Rightarrow\; \alpha_{CA} = N\left(P_{fa}^{-1/N} - 1\right).$$

For the $k$-th smallest of $N$ training cells (Rohling),

$$P_{fa} = \prod_{i=0}^{k-1}\frac{N-i}{N-i+\alpha}.$$

The window has 2 guard and 8 training cells per side in range, 2 and 4 in Doppler, which gives $N = 248$. OS-CFAR uses $k = 0.75N = 186$.

**Eight channels.** The map is the mean of $L = 8$ channels, so a noise cell follows a Gamma distribution with shape $L$, not an exponential
one. The ratio to the training mean then follows $F(2L, 2LN)$, and $\alpha$ is its upper quantile. For OS-CFAR,
$P_{fa} = E[1-G_L(\alpha\, G_L^{-1}(U))]$ with $U\sim \mathrm{Beta}(k, N-k+1)$ is solved numerically ($G_L$: Gamma distribution function). The original
single-look formula is stricter than its nominal rate on such a map. Both variants are available (`cfar_looks`) and both are evaluated.

## Channel calibration

For the strongest cells near labelled objects of the development recordings, the model
$s_n = g\, e^{j(\pi n \sin\theta + \phi_n + \varphi_n)}$ is fitted by alternating between $\theta$ per snapshot and a common channel phase $\varphi_n$.
A linear phase over the array cannot be separated from a rotation of the scene, so the linear part of $\varphi_n$ is set to zero.
A remaining boresight rotation stays unknown.

## Clustering and tracking

Detections are clustered with DBSCAN in $(x, y, w v)$. Each track has the state $[x, y, v_x, v_y]$, constant velocity, and white-noise acceleration
of density $q$:

$$F=\begin{bmatrix}I & \Delta t I\\0&I\end{bmatrix},\qquad
Q = q\begin{bmatrix}\Delta t^3/3\, I & \Delta t^2/2\, I\\ \Delta t^2/2\, I & \Delta t\, I\end{bmatrix}.$$

The measurement is $z = [x, y, v]$ with $h_3 = (x v_x + y v_y)/r$ and the Jacobian row

$$\left[\frac{v_x - (x/r) h_3}{r},\; \frac{v_y - (y/r)h_3}{r},\; \frac{x}{r},\; \frac{y}{r}\right].$$

Association is a global nearest neighbour assignment with a Mahalanobis gate on position. The covariance uses the Joseph form
$P = (I-KH)P(I-KH)^T + KRK^T$, which keeps it symmetric and positive semidefinite for any gain. $\Delta t$ comes from the time stamps, so
missing frames are predicted across. The Doppler innovation is wrapped into $\pm v_{max}$.

**Observability.** One radar frame shows only the radial part of the velocity. The tangential part becomes observable from the change of
position over several frames. A new track therefore starts with a large velocity variance. A track that starts with an aliased Doppler
value can lock on to a wrong velocity. Wrapping helps only once the track is established.

## Metrics

- Detection: one-to-one assignment with a 2 m gate; recall, unmatched clusters per frame, and F1 with the lower bound of precision.
- MOTA $= 1 - (\mathrm{FN} + \mathrm{FP} + \mathrm{IDSW})/\mathrm{GT}$. It can be negative if there are more errors than objects.
- OSPA with order 2 and cut-off 5 m.
- Interval: percentile bootstrap over whole recordings, because frames of one recording are strongly correlated.

The split, thresholds and hypotheses were committed before the final run: [PROTOCOL_UW.md](PROTOCOL_UW.md).

## References

- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014.
- H. Rohling, "Radar CFAR thresholding in clutter and multiple target situations", *IEEE Trans. Aerospace and Electronic Systems*, 1983.
- Texas Instruments, "MIMO Radar", application report SWRA554.
- D. Schuhmacher, B.-T. Vo, B.-N. Vo, "A consistent metric for performance evaluation of multi-object filters", *IEEE Trans. Signal Processing*, 2008.
- K. Bernardin, R. Stiefelhagen, "Evaluating multiple object tracking performance: the CLEAR MOT metrics", *EURASIP Journal on Image and Video Processing*, 2008.
- Dataset: see [DATASET.md](DATASET.md).
