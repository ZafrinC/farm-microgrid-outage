# Farm microgrid under grid outages

Hourly simulator of a solar irrigation farm with a battery, a pump and an elevated tank. It compares rule-based control with model predictive control (MPC) during grid outages.

## Run it

Python 3.9 or later.

```
pip install -r requirements.txt
cd python
python check.py             # compares the Python port with the saved MATLAB runs
python run_all.py --quick   # short test, 4 windows per setting
python run_all.py           # all added experiments, about 25 minutes on two cores
python run_extra.py         # several outages, tuned S4, wear-aware MPC, about 20 minutes (--quick for a test)
python run_accounts.py      # full-window cost accounts at three tariffs, about 9 minutes (--quick for a test)
```

New results are written to `output/` or `output_quick/`.

## Folders

| Folder | Content |
| --- | --- |
| `python/` | Simulator and controllers (`fmg.py`), data loader, check and experiment scripts |
| `matlab/` | Original simulator and the scripts of the first experiments (Optimization Toolbox needed for MPC) |
| `data/` | NASA POWER weather for Rajshahi 2021-2025, the 449 windows, outage start hours, and every saved MATLAB run |
| `results_matlab/` | Saved results of settings S0 to S3, the frozen plan, tuned values and price sensitivity |
| `results_python/` | Results of the added experiments |

To run the MATLAB scripts, put the NASA csv file in the `matlab/` folder and run `prepareNASAWindows.m` first.

## Settings

| Setting | Outage | Essential load | Start |
| --- | --- | --- | --- |
| S0 | 12 h | 0.5 kW | Any hour of day 2, all seasons |
| S1 | 24 h | 1.0 kW | Any hour of day 2, all seasons |
| S2 | 24 h | 1.0 kW | Evening, lowest-sun windows |
| S3 | 36 h | 1.5 kW | Evening, lowest-sun windows |

## Result columns

`U` unserved essential energy (kWh); `W` water deficit on days 2 to 4 and `W_out` during the outage (m3); `C` grid cost on days 2 to 4 and `C96` over the window (USD at 0.10 USD/kWh); `cyc` battery cycles; `Lserv` non-essential load served on days 2 to 4 (kWh); `Eend`, `Vend` final battery energy and tank volume.

`cyc96` battery cycles over the full window; `L96` non-essential load served over the full window (kWh).

Net saving in the paper = cut in `C96`, minus the grid value of energy (0.95 kWh per kWh stored) and water (0.30 kWh/m3) left short at the end, minus 0.05 USD per kWh of extra shed load, minus wear per extra cycle (0.5625 USD for 9 kWh at 250 USD/kWh and 4000 cycles).

## What is not original

The MATLAB script that produced S0 to S3 is no longer available. Its saved results are complete, and the following parts were handled as described:

- **Outage start hours** were recovered by matching the saved runs.
- **Always-boost** was reconstructed. It reproduces all 1200 saved runs.
- **MPC reserve weights** (0.02 for battery and tank) were recovered by matching saved runs. Unserved energy and water agree in every run checked; mean grid cost agrees within 0.01 USD.
- **Tuned MPC values at 0.50 and 1.00 USD/kWh** were not saved. 24 h with full reserve reproduces the saved means; `run_accounts.py` prints the comparison.
- **Rule-F** is not included. Only its saved results are.
- **The original warning signal of S0 to S3** is not included. In the saved runs, removing the signal changes mean unserved energy by at most 0.002 kWh. The added experiments use the signal defined in `run_all.py`.

Weather data: NASA POWER, https://power.larc.nasa.gov
