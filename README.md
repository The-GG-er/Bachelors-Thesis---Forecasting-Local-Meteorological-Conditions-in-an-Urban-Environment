This repository contains all the scripts used for data preprocessing, as well as input and target object creation for an ESN model.
All the pipelines were used in order to proceed with my bachelors thesis requirements in ESN weather conditions forecasting.

Each of the scripts has a short description and comments where needed.

Scripts:
1)  No more NaN multi                    :  Deals with missing values.
2)  Stationary Input multi               :  Stadardizes the data for ESN usage.
3)  covariances                          :  Produces the correlation matrix for the timeseries.
4)  the 24er                             :  Temporally aligns the timeseries data.
5)  set task multi                       :  Creates the input and target object for the ESN training.
6)  smoother multi                       :  Applies the selected smoothing methods on the timeseries data.
7)  Fourier Denoiser                     :  Applies the selected Hard Cutoff Fourier denoising method on the timeseries data.
8)  Automatic Fourier                    :  Applies the selected Adaptive Threshold Fourier denoising method on the timeseries data.
9)  Calculate Extrema Metrics            :  Calculates the metrics on the timeseries with high amount of dynamic patterns (meaning the raw or the Adaptive Threshold data, that include the diurnal cycle).
10) Calculate Extrema Metrics smoothed   :  Calculates the metrics on the timeseries with low amount of dynamic patterns (meaning the smoothed or the Hard Cutoff data, that don't include the diurnal cycle).
