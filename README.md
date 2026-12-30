# SHORE-Blend final model and derived analysis dataset
Proposed repository title: Adaptive forecasting under cumulative risk constraints with delayed feedback and permanent sensor loss
Yuda Irawan, Refni Wahyuni, Junadhi

## Scope
Only the final SHORE-Blend implementation with multiplier 1.0499 is provided. No candidate checkpoints, risk sweeps or historical model variants are included. The data are derived analytical inputs, not original station measurements. The three fixed upstream forecast series are required features of Blend. The scripts refit the final adaptive layer, not the upstream forecasting systems. These data cannot establish the absence of training overlap. The package does not reproduce the comparator training, the statistical analyses of the alternative models, or the separate permanent-loss stress study.

## Reproduction
Extract into a new directory. On Linux use Python 3, NumPy and pandas (see requirements.txt), g++ supporting C++17 and Bash. Run the checksum check before compilation. Assertions must be enabled.

    sha256sum -c SHA256SUMS
    bash run.sh --single
    bash run.sh

The full run checks the last fitted coefficients at 1e-9 absolute tolerance, scored predictions at 1e-8 and mean loss at 1e-10 against index.csv. The first 138 main streams have 178817 scored cases. The UK2023 temporal check adds 2674 and NewTW adds 2865 in two streams each. These additional checks must remain separate. One file corresponds to a panel and interruption mode (obs = observed gaps, sim = simulated gaps). Network and panel identifiers are in index.csv. Rows are in chronological order at one-hour intervals. A target is defined six hours ahead. The report can be applied seven hourly steps after issuance. m = active issue and h = scored subset in the source code. Calendar dates and station coordinates are not needed for this replay. Only the final fitted coefficients are saved. A single final coefficient matrix must not be applied retrospectively across the entire evaluation period.

## Arrays in each compressed NumPy dataset
- J, E, F: reference, extended regional and incumbent raw predictions, respectively (hour by threshold). Probabilities and target proportions are on a zero-to-one scale.
- q: three concentration cutoffs from the first 1416 calibration hours, in micrograms per cubic metre.
- a: estimated probability of a full report. lag_level: four masked, scaled and clipped site features lagged seven hours. Missing entries are zero with explicit masks reconstructed from O.
- O: availability of each of four site labels at verification. I: threshold exceedance indicators. Where O is false, entries are placeholders excluded from training. Both arrays are indexed by original issue and unavailable for fitting until lag seven.
- active and score: Boolean vectors. y: verified target proportions, missing off the scoring mask. y is used only in the evaluation step.
- coef: 4 by 26 by 3 station coefficients for the last 48-hour update block. issued: three final released forecasts for each scored row in mask order. Sequential refitting regenerates earlier predictions.
- index.csv: cohort, region, panel, mode, number scored, active count, underlying complete fraction, file, reproduced mean squared loss and archived final loss. The reference column records the archived result, not the protected J score.

## Provenance
This is a derived research dataset from archived SHORE forecasting streams. Canada uses 2023 records. External panels use UK AURN 2025, New South Wales 2021, Taiwan Ministry of Environment 2023 and AirKorea 2023. Taiwan2022 reuses the Taiwan stations. Transfer, Replay and Time are historical panels. Supplemental UK2023 and NewTW use AURN and Taiwan MOENV respectively. Derived records are supplied for author review. Confirm reuse rights and assign repository terms before redistribution. No licence to third-party source archives is implied.
