#  Surrogates for Information Dynamics (SID) Toolbox

MATLAB toolbox with implementations of surrogate techniques for assessing the presence of self-dependencies, nonlinearities, and coupling in univariate and bivariate systems.

The parameters for the main estimation functions surr_ISknn and surr_MIRknn are the following:
* Y - the analyzed multivariate process, organized as a matrix with rows as samples and columns as processes,
* V - the assigned embedding vector,
* jj - index of the column for one investigated process,
* ii - index of the column for the second investigated process (MIR only),
* k - number of neighbors for the KNN estimation,
* metric - distance metric for the KNN estimation,
* surr - parameter determining which type of surrogate to be created before estimating the measure,
* minShift - minimum shift for the cyclic permutation (_surr_ = 3, optional, default 1), and
* shift - fixed shift for the cyclic permutation in place of the random one (_surr_ = 3, optional).

To enable the creation of the proposed surrogates, the functionality is controlled with the surr parameter, where for _surr_ = 1 the function applies the shuffling method on defined columns of the observation matrix, for _surr_ = 2 applies the IAAFT method, for _surr_ = 3 applies the cyclic permutation on defined columns of the observation matrix, and for _surr_ = 0 it does not apply any surrogate method and the measure is estimated from the original data.

**Cyclic permutation (_surr_ = 3).** The rows of the observation matrix of one process are rotated by a shift _s_ (function surr_CyclColumn), drawn uniformly between minShift and N - minShift, where N is the number of rows. In surr_MIRknn the present and past states [y_n, Y_n^q] of the process jj are rotated jointly, while those of the process ii are kept in place. In surr_ISknn the present y_n is rotated with respect to its own past. Unlike the random shuffle, the rotation keeps the order of the rows, and therefore the autocorrelation of the rotated process. The shuffle produces surrogates whose dispersion corresponds to independent samples, which can make the MIR test too liberal when both processes are autocorrelated in the same frequency band. Unlike a circular shift of the original series, the rotation is applied after the embedding, so that no embedding vector contains samples from both ends of the series. For the IS, the shuffle (_surr_ = 1) remains the reference test, since under the null hypothesis the process has no serial dependence. The cyclic permutation keeps part of the storage when the autocorrelation at lags of the order of minShift is not negligible.

The null distribution can be built from random shifts or from all admissible shifts:
```matlab
N = size(surr_ObsMat(Y, jj, V), 1);
for s = minShift:(N - minShift)
    out = surr_MIRknn(Y, V, ii, jj, k, 3, metric, minShift, s);
    MIR_surr(s - minShift + 1) = out.I_XY2;
end
```

In order to demonstrate the functionality of the proposed methods, 2 demo scripts are placed within the root directory of the toolbox, /SID, along with a single sample data obtained from (Faes et al., 2011) concerning the RR and respiration series.

In both demo IS estimation and demo MIR estimation, we demonstrate the steps to evaluate the significance of the measure and the presence of nonlinearities within the RR series and respiration series. The script goes through a basic collection of steps which can be condensed as:
* loading and applying z-score normalization on the data,
* defining the parameters needed for the measure estimations,
* applying the measure estimation function with the surr parameter 0,
* applying the measure estimation function with the surr parameter 1 and 2, repeated num surrogates times,
* applying the measure estimation function with the surr parameter 3 for all shifts from minShift to N - minShift (demo MIR estimation only, with evenly spaced shifts when there are more than num surrogates),
* obtaining the percentile values and comparing them to the originally estimated measure.

Along with the demo scripts, all the codes used in simulations to test the proposed surrogate framework (Pinto et al., 2024) are presented in the _/Simulations_ folder.

**References:**

* Faes, L., Nollo, G., and Porta, A. (2011). Information domain approach to the investigation of cardiovascular, cardio-pulmonary, and vasculo-pulmonary causal couplings. Frontiers in Physiology 2 NOV. doi:10.3389/fphys.2011.00080

* Pinto, H., Lazic, I., Antonacci, Y., Pernice, R., Gu, D., Barà, C., ... & Rocha, A. P. (2024). Testing dynamic correlations and nonlinearity in bivariate time series through information measures and surrogate data analysis. Frontiers in Network Physiology, 4, 1385421.
