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
# Various functions for fitting a linear model to data, including nested
# sampling, linear least squares. Includes residual plotting, posteriors and 
# a periodogram analysis.
# 
# ########################################################################### #
import numpy as np
from itertools import cycle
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

class linear_fitter(object):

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
        self.labels = np.array(labels) if labels is not None else None
        self.prior = prior.copy() if prior else None
        self.verbose = verbose
        if bounds is None:
            # use +- 3 sigma prior as bounds
            self.bounds = {
                'm': [prior['m'][0] - 3 * prior['m'][1], prior['m'][0] + 3 * prior['m'][1]],
                'b': [prior['b'][0] - 3 * prior['b'][1], prior['b'][0] + 3 * prior['b'][1]]
            }
        self.results = None
        self.fit_nested()

    def fit_nested(self):
        """ Fit a linear model to data using nested sampling. """

        freekeys = ['m', 'b']
        boundarray = np.array([self.bounds[k] for k in freekeys])
        bounddiff = np.diff(boundarray, 1).reshape(-1)
        self.epochs = np.round((self.data - np.mean(self.bounds['b'])) / np.mean(self.bounds['m']))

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
        self.model = self.epochs * self.parameters['m'] + self.parameters['b']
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
        if self.labels is not None and self.labels.size:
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
        epochs = (np.linspace(self.data.min() - 7, self.data.max() + 7, 1000) -
                  self.parameters['b']) / self.parameters['m']

        # set the y-axis limits
        depoch = self.epochs.max() - self.epochs.min()
        ax.set_xlim([self.epochs.min() - depoch * 0.01, self.epochs.max() + depoch * 0.01])

        plot_timing_bands(ax, self, epochs, ['m', 'b'], show_2sigma, prior_name, ylim)

        ax.axhline(0, color='black', alpha=0.5, ls='--',
                   label="Period: {:.7f}+-{:.7f} days\nT_mid: {:.7f}+-{:.7f} days".format(self.parameters['m'],
                                                                                         self.errors['m'],
                                                                                         self.parameters['b'],
                                                                                         self.errors['b']))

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
            'm': 'Period [day]',
            'b': 'T_mid [days, input scale]',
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

    def plot_periodogram(self, minper=0, maxper=0, maxper2=50):
        """Measure Fourier amplitudes in days and periods in epochs."""
        return plot_periodogram(self, minper, maxper, minper + 1 if minper else 4., maxper2)


class non_linear_fitter(object):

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
        self.labels = np.array(labels) if labels is not None else None
        self.prior = prior.copy() if prior else None
        self.verbose = verbose
        if bounds is None:
            # use +- 3 sigma prior as bounds
            # prior is list of tuples (mean, std)
            self.bounds = {
                'P': [prior['P'][0] - 3 * prior['P'][1], prior['P'][0] + 3 * prior['P'][1]],
                't0': [prior['t0'][0] - 3 * prior['t0'][1], prior['t0'][0] + 3 * prior['t0'][1]],
                'dPdN': [prior['dPdN'][0] - 3 * prior['dPdN'][1], prior['dPdN'][0] + 3 * prior['dPdN'][1]]
            }
        self.results = None
        self.fit_nested()

    def fit_nested(self):
        """ Fit a linear model to data using nested sampling. """

        freekeys = ['P', 't0', 'dPdN']
        boundarray = np.array([self.bounds[k] for k in freekeys])
        bounddiff = np.diff(boundarray, 1).reshape(-1)

        # orbital epochs (N)
        self.epochs = np.round((self.data - np.mean(self.bounds['t0'])) / np.mean(self.bounds['P']))

        def loglike(pars):
            # chi-squared
            # tmid = t0 + N*P + 0.5*dPdN*N**2 (eq 3 from paper)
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
        self.model = self.parameters['t0'] + self.epochs * self.parameters['P'] #+ 0.5 * self.parameters['dPdN'] * self.epochs ** 2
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
        if self.labels is not None and self.labels.size:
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
        epochs = (np.linspace(self.data.min() - 7, self.data.max() + 365*5, 1000) -
                  self.parameters['t0']) / self.parameters['P']

        # set the y-axis limits
        depoch = self.epochs.max() - self.epochs.min()
        #ax.set_xlim([self.epochs.min() - depoch * 0.01, self.epochs.max() + depoch * 0.01])

        plot_timing_bands(ax, self, epochs, ['P', 't0', 'dPdN'], show_2sigma, prior_name, ylim)

        ax.axhline(0, color='black', alpha=0.5, ls='--',
                   label="Period: {:.7f}+-{:.7f} days\nT_mid: {:.7f}+-{:.7f} days".format(self.parameters['P'],
                                                                                         self.errors['P'],
                                                                                         self.parameters['t0'],
                                                                                         self.errors['t0']))
        
        # dPdN model
        model_diff = 0.5 * self.parameters['dPdN'] * epochs ** 2
        ax.plot(epochs, model_diff * 24 * 60, color='cyan', alpha=0.5, ls='--',
                label="dPdN: {:.2e}+-{:.2e} days/epoch".format(self.parameters['dPdN'], self.errors['dPdN']))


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
            't0': 'T_mid [days, input scale]',
            'dPdN': 'dPdN [day/epoch]'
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
