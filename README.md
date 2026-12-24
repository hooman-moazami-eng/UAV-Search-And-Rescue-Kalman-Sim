# UAV-Search-And-Rescue-Kalman-Sim

MATLAB simulation of a **vision-based UAV Search and Rescue (SAR)** mission featuring lawnmower path coverage, probabilistic camera FOV detection with false positives, and a constant-velocity **linear Kalman filter** for moving-target tracking.

## Features
- **Lawnmower Search Pattern:** Configurable strip width and area boundaries transitioning automatically from `SEARCH` to `TRACK` mode upon detection.
- **Noisy Camera Model:** Configurable detection probability ($P_d = 0.95$), false-positive rate ($P_{fa} = 0.02$), and Gaussian pixel measurement noise.
- **Kalman Filter Evaluation:** Compares **raw camera measurement RMSE** against **Kalman-filtered position estimate RMSE** over the mission horizon.
- **Reproducible Figures:** Fixed seed (`rng(42)`) exporting `figures/sar_trajectory.png` and `figures/detection_timeline.png`.

## How to Run
Run `uav_sar_kalman_sim.m` in MATLAB (set `ENABLE_LIVE_ANIM = false;` for headless runs).

## Author
- **Hooman Moazami** · [ORCID](https://orcid.org/0009-0006-5404-8909) · hoomanmoazami@gmail.com
