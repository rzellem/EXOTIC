# ########################################################################### #
#    Copyright (c) 2019-2020, California Institute of Technology.
#    All rights reserved.  Based on Government Sponsored Research under
#    contracts NNN12AA01C, NAS7-1407 and/or NAS7-03001.
#
#    Redistribution and use in source and binary forms, with or without
#    modification, are permitted provided that the following conditions
#    are met:
#      1. Redistributions of source code must retain the above copyright
#         notice, this list of conditions and the following disclaimer.
#      2. Redistributions in binary form must reproduce the above copyright
#         notice, this list of conditions and the following disclaimer in
#         the documentation and/or other materials provided with the
#         distribution.
#      3. Neither the name of the California Institute of
#         Technology (Caltech), its operating division the Jet Propulsion
#         Laboratory (JPL), the National Aeronautics and Space
#         Administration (NASA), nor the names of its contributors may be
#         used to endorse or promote products derived from this software
#         without specific prior written permission.
#
#    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
#    "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
#    LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
#    A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE CALIFORNIA
#    INSTITUTE OF TECHNOLOGY BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
#    SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
#    TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
#    PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
#    LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
#    NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
#    SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
# ########################################################################### #
#    EXOplanet Transit Interpretation Code (EXOTIC)
#    # NOTE: See companion file version.py for version info.
# ########################################################################### #
# ########################################################################### #
# Various functions for fitting a linear model to data, including nested 
# sampling, linear least squares. Includes residual plotting, posteriors and 
# a periodogram analysis.
# 
# ########################################################################### #
import numpy as np
from itertools import cycle
import statsmodels.api as sm
import matplotlib.pyplot as plt
try:
    from ._timing import plot_periodogram, plot_timing_bands
except ImportError:
    from _timing import plot_periodogram, plot_timing_bands

try:
    from ultranest import ReactiveNestedSampler
except ImportError:
    print("Warning: ultranest not installed. Nested sampling will not work.")

try:
    from plotting import corner
except ImportError:
    from .plotting import corner


class ephemeris_fitter(object):

    def __init__(self, data, dataerr, bounds=None, prior=None, labels=None, verbose=True):
        """
        Fit a linear model to data using nested sampling.

        Parameters
        ----------
        data : array
            Mid-times in days on one common time scale. No conversion is performed.
        dataerr : array
            Error on data.
        bounds : dict, optional
            Bounds on parameters. Dictionary of tuples/list
        prior : dict, optional
            Prior on parameters for slope and intercept. Dictionary of tuples/list
        """
        self.data = data
        self.dataerr = dataerr
        self.bounds = bounds
        if labels is not None:
            self.labels = np.array(labels)
        else:
            self.labels = np.array(["Data"]*len(data))
        self.prior = prior.copy() if prior else None
        self.verbose = verbose

        # if no bounds use prior
        if bounds is None:
            # use +- 5 sigma prior as bounds
            self.bounds = {
                'P': [prior['P'][0] - 5 * prior['P'][1], prior['P'][0] + 5 * prior['P'][1]],
                'T0': [prior['T0'][0] - 5 * prior['T0'][1], prior['T0'][0] + 5 * prior['T0'][1]]
            }
        self.results = None
        self.fit_nested()

    def fit_nested(self):
        """ Fit a linear model to data using nested sampling. """
        freekeys = ['P', 'T0']
        boundarray = np.array([self.bounds[k] for k in freekeys])
        bounddiff = np.diff(boundarray, 1).reshape(-1)
        self.epochs = np.round((self.data - np.mean(self.bounds['T0'])) / np.mean(self.bounds['P']))

        def loglike(pars):
            # chi-squared
            model = pars[0] * self.epochs + pars[1]
            return -0.5 * np.sum(((self.data - model) / self.dataerr) ** 2)

        def prior_transform(upars):
            # transform unit cube to prior volume
            return (boundarray[:, 0] + bounddiff * upars)

        # estimate slope and intercept
        noop = lambda *args, **kwargs: None
        if self.verbose:
            self.results = ReactiveNestedSampler(freekeys, loglike, prior_transform).run(max_ncalls=4e5,
                                                                                         min_num_live_points=420,
                                                                                         show_status=True)
        else:
            self.results = ReactiveNestedSampler(freekeys, loglike, prior_transform).run(max_ncalls=4e5,
                                                                                         min_num_live_points=420,
                                                                                         show_status=False,
                                                                                         viz_callback=noop)
        # alloc data for best fit + error
        self.errors = {}
        self.quantiles = {}
        self.parameters = {}

        for i, key in enumerate(freekeys):
            self.parameters[key] = self.results['maximum_likelihood']['point'][i]
            self.errors[key] = self.results['posterior']['stdev'][i]
            self.quantiles[key] = [
                self.results['posterior']['errlo'][i],
                self.results['posterior']['errup'][i]]

        # final model
        self.model = self.epochs * self.parameters['P'] + self.parameters['T0']
        self.residuals = self.data - self.model

    def plot_oc(self, savefile=None, ylim='none', show_2sigma=False, prior_name="Prior"):
        """ Plot the data in the form of residuals vs. time

        Parameters
        ----------
        savefile : str, optional
            Save the figure to a file.
        ylim : str, optional
            Set the y-axis limits. Default is 'none'. Can be prior, average, or none.
        show_2sigma : bool, optional
            Show a fill between using the 2 sigma limits. Default is False (aka 1 sigma)
        """

        # set up the figure        
        fig, ax = plt.subplots(1, figsize=(9, 6))

        # check if labels are not None
        if self.labels is not None:
            # find unique set of labels
            ulabels = np.unique(self.labels)
            # set up a color/marker cycle
            markers = cycle(['o', 'v', '^', '<', '>', 's', '*', 'h', 'H', 'D', 'd', 'P', 'X'])
            colors = cycle(['black', 'blue', 'green', 'orange', 'purple', 'grey', 'magenta', 'cyan', 'lime'])

            # plot each label separately
            for i, ulabel in enumerate(ulabels):
                # find where the label matches
                mask = self.labels == ulabel
                ax.errorbar(self.epochs[mask], self.residuals[mask] * 24 * 60, yerr=self.dataerr[mask] * 24 * 60,
                            ls='none', marker=next(markers), color=next(colors), label=ulabel)
        else:
            # plot the data/residuals
            ax.errorbar(self.epochs, self.residuals * 24 * 60, yerr=self.dataerr * 24 * 60,
                        ls='none', marker='o', color='black')

        ylower = (self.residuals.mean() - 3 * np.std(self.residuals)) * 24 * 60
        yupper = (self.residuals.mean() + 3 * np.std(self.residuals)) * 24 * 60

        # upsample data
        epochs = (np.linspace(self.data.min() - 7, self.data.max() + 7, 1000) -
                  self.parameters['T0']) / self.parameters['P']

        # set the y-axis limits
        depoch = self.epochs.max() - self.epochs.min()
        ax.set_xlim([self.epochs.min() - depoch * 0.01, self.epochs.max() + depoch * 0.01])

        plot_timing_bands(ax, self, epochs, ['P', 'T0'], show_2sigma, prior_name, ylim)

        ax.axhline(0, color='black', alpha=0.5, ls='--',
                   label="Period: {:.7f}+-{:.7f} days\nT_mid: {:.7f}+-{:.7f} days".format(self.parameters['P'],
                                                                                         self.errors['P'],
                                                                                         self.parameters['T0'],
                                                                                         self.errors['T0']))

        # TODO sig figs
        # lclabel2 = r"$T_{mid}$ = %s $\pm$ %s BJD$_{TDB}$" %(
        #    str(round_to_2(self.parameters['tmid'], self.errors.get('tmid',0))),
        #    str(round_to_2(self.errors.get('tmid',0)))
        # )

        ax.legend(loc='best')
        ax.set_xlabel("Epoch [number]", fontsize=14)
        ax.set_ylabel("Residuals [min]", fontsize=14)
        ax.grid(True, ls='--')
        return fig, ax

    def plot_triangle(self):
        """ Create a posterior triangle plot of the results. """
        ranges = []
        mask1 = np.ones(len(self.results['weighted_samples']['logl']), dtype=bool)
        mask2 = np.ones(len(self.results['weighted_samples']['logl']), dtype=bool)
        mask3 = np.ones(len(self.results['weighted_samples']['logl']), dtype=bool)
        titles = []
        labels = []
        flabels = {
            'P': 'Period [day]',
            'T0': 'T_mid [days, input scale]',
        }
        for i, key in enumerate(self.quantiles):
            labels.append(flabels.get(key, key))
            titles.append(f"{self.parameters[key]:.7f} +-\n {self.errors[key]:.7f}")

            # set the axes limits for the plots
            ranges.append([
                self.parameters[key] - 5 * self.errors[key],
                self.parameters[key] + 5 * self.errors[key]
            ])

            if key == 'a2' or key == 'a1':
                continue

            # create masks for contouring on sigma bounds
            mask3 = (mask3 &
                     (self.results['weighted_samples']['points'][:, i] > (self.parameters[key] - 3 * self.errors[key])) &
                     (self.results['weighted_samples']['points'][:, i] < (self.parameters[key] + 3 * self.errors[key])))

            mask1 = (mask1 &
                     (self.results['weighted_samples']['points'][:, i] > (self.parameters[key] - self.errors[key])) &
                     (self.results['weighted_samples']['points'][:, i] < (self.parameters[key] + self.errors[key])))

            mask2 = (mask2 &
                     (self.results['weighted_samples']['points'][:, i] > ( self.parameters[key] - 2 * self.errors[key])) &
                     (self.results['weighted_samples']['points'][:, i] < (self.parameters[key] + 2 * self.errors[key])))

        chi2 = self.results['weighted_samples']['logl'] * -2
        fig = corner(self.results['weighted_samples']['points'],
                     labels=labels,
                     bins=int(np.sqrt(self.results['samples'].shape[0])),
                     range=ranges,
                     figsize=(10, 10),
                     # quantiles=(0.1, 0.84),
                     plot_contours=True,
                     levels=[np.percentile(chi2[mask1], 95), np.percentile(chi2[mask2], 95),
                             np.percentile(chi2[mask3], 95)],
                     plot_density=False,
                     titles=titles,
                     data_kwargs={
                         'c': chi2,  # color code by chi2
                         'vmin': np.percentile(chi2[mask3], 1),
                         'vmax': np.percentile(chi2[mask3], 95),
                         'cmap': 'viridis',
                     },
                     label_kwargs={'labelpad': 50, },
                     hist_kwargs={'color': 'black', }
                     )
        return fig

    def plot_periodogram(self, minper=0, maxper=0, minper2=0, maxper2=0):
        """Measure Fourier amplitudes in days and periods in epochs."""
        return plot_periodogram(self, minper, maxper, minper2, maxper2)


class decay_fitter(object):

    def __init__(self, data, dataerr, bounds=None, prior=None, labels=None, verbose=True):
        """
        Fit a Non-linear model to data using nested sampling.
        https://arxiv.org/pdf/2211.05646.pdf eq. 3

        Parameters
        ----------
        data : array
            Mid-times in days on one common time scale. No conversion is performed.
        dataerr : array
            Error on data.
        bounds : dict, optional
            Bounds on parameters. Dictionary of tuples/list
        prior : dict, optional
            Prior on parameters for slope and intercept. Dictionary of tuples/list
        """
        self.data = data
        self.dataerr = dataerr
        self.bounds = bounds
        if labels is not None:
            self.labels = np.array(labels)
        else:
            self.labels = np.array(["Data"]*len(data))
        self.prior = prior.copy() if prior else None
        self.verbose = verbose
        if bounds is None:
            # use +- 3 sigma prior as bounds
            # prior is list of tuples (mean, std)
            self.bounds = {
                'P': [prior['P'][0] - 3 * prior['P'][1], prior['P'][0] + 3 * prior['P'][1]],
                'T0': [prior['T0'][0] - 3 * prior['T0'][1], prior['T0'][0] + 3 * prior['T0'][1]],
                'dPdN': [prior['dPdN'][0] - 3 * prior['dPdN'][1], prior['dPdN'][0] + 3 * prior['dPdN'][1]]
            }
        self.results = None
        self.fit_nested()

    def fit_nested(self):
        """ Fit a linear model to data using nested sampling. """

        freekeys = ['P', 'T0', 'dPdN']
        boundarray = np.array([self.bounds[k] for k in freekeys])
        bounddiff = np.diff(boundarray, 1).reshape(-1)

        # orbital epochs (N)
        self.epochs = np.round((self.data - np.mean(self.bounds['T0'])) / np.mean(self.bounds['P']))

        def loglike(pars):
            # chi-squared
            # tmid = T0 + N*P + 0.5*dPdN*N**2 (eq 3 from paper)
            model = pars[0] * self.epochs + pars[1] + 0.5 * pars[2] * self.epochs ** 2
            return -0.5 * np.sum(((self.data - model) / self.dataerr) ** 2)

        def prior_transform(upars):
            # transform unit cube to prior volume
            return (boundarray[:, 0] + bounddiff * upars)

        # estimate slope and intercept
        noop = lambda *args, **kwargs: None
        if self.verbose:
            self.results = ReactiveNestedSampler(freekeys, loglike, prior_transform).run(max_ncalls=4e5,
                                                                                         min_num_live_points=420,
                                                                                         show_status=True)
        else:
            self.results = ReactiveNestedSampler(freekeys, loglike, prior_transform).run(max_ncalls=4e5,
                                                                                         min_num_live_points=420,
                                                                                         show_status=False,
                                                                                         viz_callback=noop)
        # alloc data for best fit + error
        self.errors = {}
        self.quantiles = {}
        self.parameters = {}

        for i, key in enumerate(freekeys):
            self.parameters[key] = self.results['maximum_likelihood']['point'][i]
            self.errors[key] = self.results['posterior']['stdev'][i]
            self.quantiles[key] = [
                self.results['posterior']['errlo'][i],
                self.results['posterior']['errup'][i]]

        # final model
        self.model = self.parameters['T0'] + self.epochs * self.parameters['P'] #+ 0.5 * self.parameters['dPdN'] * self.epochs ** 2
        self.residuals = self.data - self.model

    def plot_oc(self, savefile=None, ylim='none', show_2sigma=False, prior_name="Prior"):
        """ Plot the data in the form of residuals vs. time

        Parameters
        ----------
        savefile : str, optional
            Save the figure to a file.
        ylim : str, optional
            Set the y-axis limits. Default is 'none'. Can be prior, average, or none.
        show_2sigma : bool, optional
            Show a fill between using the 2 sigma limits. Default is False (aka 1 sigma)
        """

        # set up the figure        
        fig, ax = plt.subplots(1, figsize=(9, 6))

        # check if labels are not None
        if self.labels is not None:
            # find unique set of labels
            ulabels = np.unique(self.labels)
            # set up a color/marker cycle
            markers = cycle(['o', 'v', '^', '<', '>', 's', '*', 'h', 'H', 'D', 'd', 'P', 'X'])
            colors = cycle(['black', 'blue', 'green', 'orange', 'purple', 'grey', 'magenta', 'cyan', 'lime'])

            # plot each label separately
            for i, ulabel in enumerate(ulabels):
                # find where the label matches
                mask = self.labels == ulabel
                # plot the data/residuals
                ax.errorbar(self.epochs[mask], self.residuals[mask] * 24 * 60, yerr=self.dataerr[mask] * 24 * 60,
                            ls='none', marker=next(markers), color=next(colors), label=ulabel)
        else:
            # plot the data/residuals
            ax.errorbar(self.epochs, self.residuals * 24 * 60, yerr=self.dataerr * 24 * 60,
                        ls='none', marker='o', color='black')

        ylower = (self.residuals.mean() - 3 * np.std(self.residuals)) * 24 * 60
        yupper = (self.residuals.mean() + 3 * np.std(self.residuals)) * 24 * 60

        # upsample data
        # SET limits on x-axis here
        epochs = (np.linspace(self.data.min() - 7, self.data.max() + 365*5, 1000) -
                  self.parameters['T0']) / self.parameters['P']

        # set the y-axis limits
        depoch = self.epochs.max() - self.epochs.min()
        #ax.set_xlim([self.epochs.min() - depoch * 0.01, self.epochs.max() + depoch * 0.01])

        plot_timing_bands(ax, self, epochs, ['P', 'T0', 'dPdN'], show_2sigma, prior_name, ylim)

        ax.axhline(0, color='black', alpha=0.5, ls='--',
                   label="Period: {:.7f}+-{:.7f} days\nT_mid: {:.7f}+-{:.7f} days".format(self.parameters['P'],
                                                                                         self.errors['P'],
                                                                                         self.parameters['T0'],
                                                                                         self.errors['T0']))
        
        # dPdN model
        model_diff = 0.5 * self.parameters['dPdN'] * epochs ** 2
        ax.plot(epochs, model_diff * 24 * 60, color='cyan', alpha=0.5, ls='--',
                label="dP/dN: {:.2e}+-{:.2e} days/epoch".format(self.parameters['dPdN'], self.errors['dPdN']))

        ax.legend(loc='best')
        ax.set_xlabel("Epoch [number]", fontsize=14)
        ax.set_ylabel("Residuals [min]", fontsize=14)
        ax.grid(True, ls='--')
        return fig, ax

    def plot_triangle(self):
        """ Create a posterior triangle plot of the results. """
        ranges = []
        mask1 = np.ones(len(self.results['weighted_samples']['logl']), dtype=bool)
        mask2 = np.ones(len(self.results['weighted_samples']['logl']), dtype=bool)
        mask3 = np.ones(len(self.results['weighted_samples']['logl']), dtype=bool)
        titles = []
        labels = []
        flabels = {
            'P': 'Period [day]',
            'T0': 'T_mid [days, input scale]',
            'dPdN': 'dPdN [day/epoch]'
        }
        for i, key in enumerate(self.quantiles):
            labels.append(flabels.get(key, key))
            if key == 'dPdN':
                titles.append(f"{self.parameters[key]:.2e} +-\n {self.errors[key]:.2e}")
            else:
                titles.append(f"{self.parameters[key]:.8f} +-\n {self.errors[key]:.8f}")

            # set the axes limits for the plots
            ranges.append([
                self.parameters[key] - 5 * self.errors[key],
                self.parameters[key] + 5 * self.errors[key]
            ])

            if key == 'a2' or key == 'a1':
                continue

            # create masks for contouring on sigma bounds
            mask3 = (mask3 &
                     (self.results['weighted_samples']['points'][:, i] > (self.parameters[key] - 3 * self.errors[key])) &
                     (self.results['weighted_samples']['points'][:, i] < (self.parameters[key] + 3 * self.errors[key])))

            mask1 = (mask1 &
                     (self.results['weighted_samples']['points'][:, i] > (self.parameters[key] - self.errors[key])) &
                     (self.results['weighted_samples']['points'][:, i] < (self.parameters[key] + self.errors[key])))

            mask2 = (mask2 &
                     (self.results['weighted_samples']['points'][:, i] > ( self.parameters[key] - 2 * self.errors[key])) &
                     (self.results['weighted_samples']['points'][:, i] < (self.parameters[key] + 2 * self.errors[key])))

        chi2 = self.results['weighted_samples']['logl'] * -2
        fig = corner(self.results['weighted_samples']['points'],
                     labels=labels,
                     bins=int(np.sqrt(self.results['samples'].shape[0])),
                     range=ranges,
                     figsize=(10, 10),
                     # quantiles=(0.1, 0.84),
                     plot_contours=True,
                     levels=[np.percentile(chi2[mask1], 95), np.percentile(chi2[mask2], 95),
                             np.percentile(chi2[mask3], 95)],
                     plot_density=False,
                     titles=titles,
                     data_kwargs={
                         'c': chi2,  # color code by chi2
                         'vmin': np.percentile(chi2[mask3], 1),
                         'vmax': np.percentile(chi2[mask3], 95),
                         'cmap': 'viridis',
                     },
                     label_kwargs={'labelpad': 50, },
                     hist_kwargs={'color': 'black', }
                     )
        return fig

if __name__ == "__main__":

    # Supply one time standard throughout. No time conversion is performed.
    # Omit ETD rows whose reference frame and time scale have not been verified.
    Tc = np.array([ # measured mid-transit times
        #Exoplanet Watch transit times array
        2457025.7867,2457347.7655,2457694.8263,2458112.8495,2458492.6454,2459532.7834,2459604.81036,2459604.8137,2459614.6365,2459616.8209,
        2459651.7466,2459903.8588,2459914.7783,2459915.8684,2459925.6921,2459939.8793,2459949.7047,2459959.5249,2459962.8037,2459973.7129,
        2459974.798,2459986.8057,2459994.4489,2460009.7312,2458867.01587,2459501.1295,

        #ExoClock transit times array
        2454508.977,2454515.525,2454801.477,2454840.769,2455123.447,2455140.91,2455147.459,2455147.459,2455148.551,2455148.552,2455158.372,
        2455158.373,2455159.464,2455159.467,2455160.556,2455163.831,2455172.562,2455192.205,2455209.669,2455210.762,2455215.129,2455230.407,
        2455238.046,2455254.419,2455265.331,2455494.53,2455494.531,2455509.81,2455510.902,2455530.547,2455542.553,2455548.011,2455565.472,
        2455566.563,2455575.296,2455575.297,2455578.569,2455589.483,2455590.576,2455598.216,2455600.397,2455600.398,2455600.398,2455601.49,
        2455601.49,2455601.49,2455603.673,2455612.404,2455623.318,2455623.319,2455624.41,2455624.41,2455663.702,2455842.693,2455842.694,
        2455876.528,2455887.442,2455887.442,2455887.442,2455888.533,2455888.534,2455888.534,2455889.625,2455890.716,2455901.63,2455903.814,
        2455903.814,2455920.185,2455923.459,2455926.733,2455939.829,2455945.287,2455946.378,2455946.379,2455947.47,2455948.561,2455951.835,
        2455952.927,2455959.475,2455960.567,2455970.39,2455971.481,2455981.304,2455982.395,2455983.487,2455984.578,2455985.67,2455996.584,
        2456000.95,2456005.315,2456006.406,2456014.046,2456175.577,2456245.427,2456249.794,2456273.805,2456282.536,2456284.719,2456297.816,
        2456302.182,2456305.455,2456319.644,2456328.376,2456329.467,2456604.505,2456605.596,2456606.688,2456607.779,2456629.607,2456630.699,
        2456654.71,2456659.076,2456662.35,2456663.441,2456664.533,2456674.356,2456677.63,2456688.544,2456694.002,2456703.824,2456711.464,
        2456719.104,2456721.287,2456722.378,2456986.502,2457010.513,2457012.696,2457033.434,2457045.438,2457046.53,2457059.627,2457060.718,
        2457067.267,2457068.358,2457103.284,2457345.579,2457368.5,2457378.321,2457390.327,2457391.418,2457426.343,2457426.344,2457427.435,
        2457451.446,2457474.364,2457486.372,2457671.913,2457691.559,2457703.564,2457706.838,2457726.484,2457727.575,2457760.318,2457765.775,
        2457766.866,2457772.324,2457773.415,2457776.689,2457786.512,2457788.695,2457800.7,2457808.34,2457809.432,2457809.434,2457810.523,
        2457832.348,2457832.351,2458026.624,2458050.635,2458060.459,2458072.462,2458073.555,2458074.647,2458077.921,2458123.76,2458124.852,
        2458132.491,2458134.675,2458136.858,2458155.41,2458155.412,2458156.503,2458159.778,2458166.326,2458178.331,2458214.347,2458411.895,
        2458467.557,2458471.923,2458478.472,2458479.564,2458490.477,2458494.843,2458501.39,2458501.392,2458506.848,2458536.315,2458537.408,
        2458871.382,2458880.113,2458883.384,2458893.209,2458903.032,2459088.575,2459148.602,2459156.242,2459157.334,2459190.076,2459194.441,
        2459194.443,2459196.623,2459197.717,2459204.264,
    ])

    Tc_error = np.array([
        0.0039,0.0058,0.0054,0.0022,0.0065,0.0024,0.00091,0.00097,0.0022,0.0018,
        0.002,0.0021,0.0065,0.0036,0.0071,0.0031,0.0044,0.0021,0.0028,0.0023,
        0.0039,0.0071,0.0015,0.0055,0.00092,0.00092,

        #ExoClock error array
        0.0002,0.00013,0.00041,0.00047,0.0007,0.000417,0.0009,0.00042,0.001,0.0013,0.00057,
        0.0013,0.00095,0.00061,0.0007,0.000324,0.00044,0.0005,0.000463,0.000405,0.00082,0.00011,
        0.00066,0.00014,0.0016,0.00048,0.00063,0.00037,0.000313,0.00077,0.00029,0.00024,0.0011,
        0.00022,0.00063,0.00079,0.0008,0.00094,0.001,0.00036,0.00083,0.00026,0.00078,0.000289,
        0.00017,0.00039,0.001,0.00088,0.0009,0.00054,0.00086,0.0014,0.00063,0.00093,0.0013,
        0.0003,0.00038,0.00062,0.00075,0.00059,0.0003,0.00038,0.0009,0.00023,0.00083,0.00093,
        0.000324,0.00046,0.0002,0.00092,0.0019,0.00079,0.00036,0.00034,0.00022,0.00028,0.00011,
        0.0001,0.00018,0.0004,0.00029,0.00029,0.00094,0.00047,0.00029,0.000324,0.000417,0.00037,
        0.0004,0.00038,0.0004,0.00023,0.00033,0.00033,0.000394,0.000301,0.0003,0.000301,0.000301,
        0.00046,0.00026,0.000382,0.00027,0.00029,0.0002,0.0003,0.00034,0.000706,0.00019,0.00043,
        0.000336,0.00034,0.00019,0.00019,0.00032,0.00028,0.000324,0.00041,0.00029,0.00029,0.00026,
        0.00034,0.00034,0.00046,0.00043,0.00039,0.000486,0.0005,0.00049,0.00049,0.000347,0.000359,
        0.00022,0.00021,0.0003,0.00042,0.0004,0.0013,0.00034,0.00033,0.00055,0.0006,0.00023,0.00021,
        0.0007,0.0013,0.00035,0.00025,0.00034,0.00037,0.00028,0.00023,0.0006,0.00028,0.00039,
        0.00024,0.00022,0.00029,0.00026,0.00048,0.00032,0.0004,0.00018,0.0009,0.00021,0.0006,
        0.0006,0.00056,0.00023,0.0003,0.0003,0.00022,0.00034,0.00028,0.00027,0.00035,0.00031,
        0.00032,0.00033,0.0005,0.00031,0.00032,0.00091,0.00034,0.00038,0.0017,0.0004,0.0005,
        0.00026,0.0006,0.0006,0.0008,0.0003,0.0009,0.0003,0.00044,0.0008,0.0007,0.0009,
        0.0003,0.0007,0.0005,0.0003,0.0013,0.0007,0.0003,0.0004,0.0003,0.0012,0.0006,
        0.0005,0.0013,0.0004,
    ])

    labels = np.full(len(Tc), 'Data')

    P = 1.0914203  # orbital period for your target

    Tc_norm = Tc - Tc.min()  # normalize the data to the first observation
    orbit = np.rint(Tc_norm / P)  # number of orbits since first observation (rounded to nearest integer)

    # make a n x 2 matrix with 1's in the first column and values of orbit in the second
    A = np.vstack([np.ones(len(Tc)), orbit]).T

    # perform the weighted least squares regression
    res = sm.WLS(Tc, A, weights=1.0 / Tc_error ** 2).fit()
    # use sm.WLS for weighted LS, sm.OLS for ordinary LS, or sm.GLS for general LS

    params = res.params  # retrieve the slope and intercept of the fit from res
    std_dev = np.sqrt(np.diagonal(res.normalized_cov_params))

    slope = params[1]
    slope_std_dev = std_dev[1]
    intercept = params[0]
    intercept_std_dev = std_dev[0]

    # 3 sigma clip based on residuals
    calculated = orbit * slope + intercept
    residuals = (Tc - calculated) / Tc_error
    mask = np.abs(residuals) < 3
    Tc = Tc[mask]
    Tc_error = Tc_error[mask]
    labels = labels[mask]

    # print(res.summary())
    # print("Params =",params)
    # print("Error matrix =",res.normalized_cov_params)
    # print("Standard Deviations =",std_dev)

    print("Weighted Linear Least Squares Solution")
    print("T0 =", intercept, "+-", intercept_std_dev)
    print("P =", slope, "+-", slope_std_dev)

    # min and max values to search between for fitting
    bounds = {
        'P': [slope - 0.1, slope + 0.1],  # orbital period
        'T0': [intercept - 0.1, intercept + 0.1]  # mid-transit time
    }

    # used to plot red overlay in O-C figure
    prior = {
        'P': [slope, slope_std_dev],  # value from WLS (replace with literature value)
        'T0': [intercept, intercept_std_dev]  # value from WLS (replace with literature value)
    }

    lf = ephemeris_fitter(Tc, Tc_error, bounds, prior=prior, labels=labels)

    lf.plot_triangle()
    plt.subplots_adjust(top=0.9, hspace=0.2, wspace=0.2)
    plt.savefig("posterior.png")
    plt.close()
    print("image saved to: posterior.png")

    fig, ax = lf.plot_oc()
    plt.tight_layout()
    plt.savefig("oc.png")
    plt.show()
    plt.close()
    print("image saved to: oc.png")

    fig, ax = lf.plot_periodogram()
    plt.tight_layout()
    plt.savefig("periodogram.png")
    plt.close()
    print("image saved to: periodogram.png")

    # min and max values to search between for fitting
    bounds = {
        'P': [P - 0.1, P + 0.1],                   # orbital period
        'T0': [intercept - 0.1, intercept + 0.1],  # mid-transit time
        'dPdN': [-0.00001, 0.00001]  # dPdN
    }

    # used to plot red overlay in O-C figure
    prior = {
        'P': [slope, slope_std_dev],  # value from WLS (replace with literature value)
        'T0': [intercept, intercept_std_dev],  # value from WLS (replace with literature value)
        'dPdN': [0, 0.0001]  # best guess
    }

    nlf = decay_fitter(Tc, Tc_error, bounds, prior=prior, labels=labels)

    nlf.plot_triangle()
    plt.subplots_adjust(top=0.9, hspace=0.2, wspace=0.2)
    plt.savefig("nl_posterior.png")
    plt.close()
    print("image saved to: nl_posterior.png")

    nfig, ax = nlf.plot_oc()
    plt.tight_layout()
    plt.savefig("nl_oc.png")
    plt.show()
    plt.close()
    print("image saved to: nl_oc.png")

    # for each free key print parameter and error
    for key in nlf.parameters:
        print(f"Parameter {key} = {nlf.parameters[key]:.2e} +- {nlf.errors[key]:.2e}")

    # TODO BIC Values