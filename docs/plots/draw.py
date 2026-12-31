# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Draw the examples and repeated experiments, without resampling them."""
import csv
import json
from style import curve, docs, hs, np, plt, save


def rows(key):
    with (docs / 'data' / (key + '.csv')).open(encoding='utf-8') as source:
        next(source)
        reader = csv.reader(source)
        fields = next(reader)
        # In the window experiment every estimate has its own adjacent spread.
        names = [fields[i-1]+' sd' if name == '±' else name for i, name in enumerate(fields)]
        assert len(set(names)) == len(names)
        return [dict(zip(names, row, strict=True)) for row in reader]


def column(data, key):
    return np.array([float(row[key]) for row in data])


def key_above(f, ax, n=2):
    f.legend(*ax.get_legend_handles_labels(), loc='outside upper center', ncol=n)


def pair(height=2.7):
    return plt.subplots(1, 2, figsize=(hs.WIDTH, height), layout='constrained')


def crests():
    t, x, y = np.loadtxt(docs/'data/crests.csv', delimiter=',', skiprows=2).T
    z = column(rows('ranks'), 'skewness')
    f = plt.figure(figsize=(hs.WIDTH, 3.15), layout='constrained')
    axes = f.subplot_mosaic('AC;BC', width_ratios=(1.85, 1))
    a, b, c = axes['A'], axes['B'], axes['C']
    for ax, v, title, colour in [(a, x, '(a) Sharpened crests', hs.WINE),
                                 (b, y, '(b) Random phases', hs.NAVY)]:
        hs.panel(ax, title)
        ax.plot(t, v, color=colour, lw=1.05)
        ax.set(xlim=(0, 120), ylim=(-4, 4), ylabel='Height', xticks=[0, 30, 60, 90, 120])
    a.tick_params(labelbottom=False)
    b.set_xlabel('Time')
    hs.panel(c, '(c) All 40 records')
    c.scatter(np.arange(1, len(z)), z[1:], facecolors='white', edgecolors=hs.NAVY, s=13)
    c.plot(0, z[0], 'D', color=hs.WINE, ms=5)
    c.set(xlim=(-3, 42), ylim=(-.06, .65), xlabel='Record number', ylabel='Skewness',
          xticks=[0, 10, 20, 30, 39])
    assert max(abs(x).max(), abs(y).max()) < 4 and -.06 < min(z) < max(z) < .65
    save(f, 'crests', 'Record zero has sharper crests than all 39 records with new phases.')
    return {name: dict(value=float(v), digits=3) for name, v in
            [('observed', z[0]), ('maximum', max(z[1:])), ('minimum', min(z[1:]))]}


def tutorials():
    t, h, run, burst = np.loadtxt(docs/'data/gauge.csv', delimiter=',', skiprows=2).T
    f, (a, b) = plt.subplots(2, 1, figsize=(hs.WIDTH, 2.55), sharex=True,
                              height_ratios=(1.9, 1), layout='constrained')
    a.plot(t, h, color=hs.NAVY, marker='o', mfc='white', ms=4, lw=1.15)
    a.axhline(1, ls='--', color=hs.SLATE, lw=1)
    a.set(yticks=[0, 1, 2], ylim=(-.25, 2.25), ylabel='Height (m)')
    b.plot(t[run > 0], run[run > 0], '^', color=hs.OCHRE, mfc='white', ms=5)
    b.plot(t[burst > 0], burst[burst > 0]-1, 'D', color=hs.TEAL, mfc='white', ms=5)
    b.set(yticks=[0, 1], yticklabels=['Burst', 'Run'], ylim=(-.55, 1.55), xticks=range(12),
          xlabel='Time (s)', xlim=(-.15, 11.15))
    save(f, 'gauge', 'The extra sample at 2.5 seconds starts a new run. A gap of one second joins it to the first burst.')

    x, t, east, west = np.loadtxt(docs/'data/travel.csv', delimiter=',', skiprows=2).T
    nx, nt = len(np.unique(x)), len(np.unique(t))
    assert np.array_equal(east[::nx], west[::nx])
    f, axes = pair(2.9)
    for ax, height, title in zip(axes, (east, west), ('(a) East', '(b) West')):
        hs.panel(ax, title)
        field = ax.pcolormesh(x.reshape(nt, nx), t.reshape(nt, nx), height.reshape(nt, nx),
                              shading='nearest', vmin=-1, vmax=1, cmap=hs.SIGNED_COLORMAP,
                              linewidth=0, rasterized=True)
        ax.set(xticks=[0, 2, 4, 6], yticks=[0, 2, 4, 6], xlabel='Position (m)')
        ax.grid(False)
    axes[0].set_ylabel('Time (s)')
    hs.colorbar(f, field, axes, 'Height (m)', ticks=[-1, 0, 1])
    save(f, 'travel', 'As time increases upwards the crests move to the right in the first field and to the left in the second. At zero position the records coincide.')

    stride, k, w, d = np.loadtxt(docs/'data/alias.csv', delimiter=',', skiprows=2).T
    f, axes = pair(2.05)
    for ax, gap, title in zip(axes, [4, 12], ['(a) Every fourth frame', '(b) Every twelfth frame']):
        select = stride == gap
        modes, freqs = np.unique(k[select]), np.unique(w[select])
        z = d[select].reshape(len(freqs), len(modes)) / d.max()
        top, side = np.unravel_index(z.argmax(), z.shape)
        assert modes[side] == (4 if gap == 4 else -4)
        assert np.isclose(freqs[top], 2 if gap == 4 else 2/3)
        hs.panel(ax, title)
        mesh = ax.pcolormesh(modes, freqs, z, shading='nearest', vmin=0, vmax=1,
                             cmap=hs.DENSITY_COLORMAP, linewidth=0, rasterized=True)
        ax.grid(False)
        ax.set(xlim=(-6.5, 6.5), ylim=(0, 2.55), xticks=[-4, 0, 4],
               yticks=[0, 2/3, 4/3, 2], yticklabels=['0', '2/3', '4/3', '2'],
               xlabel='Wavenumber (rad/m)')
        if gap == 12:
            mesh.set_clip_path(plt.Rectangle((-6.5, 0), 13, freqs[-1], transform=ax.transData))
            ax.axhline(freqs[-1], color=hs.SLATE, ls='--', lw=1.0)
            ax.text(0, 1.97, 'Above Nyquist', ha='center', va='center', color=hs.SLATE)
    axes[0].set_ylabel('Frequency (rad/s)')
    hs.colorbar(f, mesh, axes, 'Relative density', ticks=[0, .5, 1])
    save(f, 'alias', 'A crest moving east peaks at (4, 2) with every fourth frame and at (−4, 2/3) with every twelfth frame. The dashed line is the reduced Nyquist frequency.')


def direction():
    w, gauge, right, left = np.loadtxt(docs/'data/direction.csv', delimiter=',', skiprows=2).T
    f, (a, b) = pair(2.85)
    hs.panel(a, '(a) One fixed gauge')
    hs.panel(b, '(b) Two spatial modes')
    a.plot(w, gauge, color=hs.INK, marker='.', ms=4, lw=1.3)
    for i, (values, label) in enumerate([(right, 'Right  (k = 3 rad/m)'),
                                          (left, 'Left  (k = −5 rad/m)')]):
        curve(b, i, w, values, label)
    top = max(gauge.max(), right.max(), left.max())
    for ax in (a, b):
        ax.set(xlim=(0, 5), ylim=(-.04*top, 1.08*top), xticks=range(6),
               xlabel='Angular frequency (rad/s)')
    a.set_ylabel('Density (m² s/rad)')
    key_above(f, b)
    save(f, 'direction', 'The gauge sees two peaks. The field resolves the lower frequency as a rightward wave and the higher one as a leftward wave.')


def errors():
    f, (a, b) = pair()
    data = rows('surrogates')
    trials = [1, 3, 10, 30, 100]
    for ax, key, title, label in [(a, 'distance of the spectra', '(a) Spectral mismatch', 'Relative distance'),
                                  (b, 'flatness', '(b) Flatness of increments', 'Rejections (%)')]:
        for j, kind in enumerate(['memory', 'crests', 'bound', 'bursts']):
            values = [r for r in data if r['kind'] == 'iterated' and r['record'] == kind]
            curve(ax, j, trials, column(values, key)*(100 if ax is b else 1), kind.capitalize())
        hs.panel(ax, title)
        ax.set(xscale='log', xlabel='Iteration limit', ylabel=label)
        ax.set_xticks(trials, labels=trials)
        ax.minorticks_off()
    a.set_yscale('log')
    b.axhline(10, color=hs.SLATE, ls=':', lw=1)
    key_above(f, a, 4)
    save(f, 'surrogates', 'As the spectra become closer, the rejection rate can rise far above ten per cent.')

    f, axes = pair()
    for j, ax in enumerate(axes):
        data = [r for r in rows('bars') if float(r['variance of log σ']) == j*.25]
        hs.panel(ax, ['(a) Steady sea', '(b) Varying variance'][j])
        for i, name in enumerate(['pooled', 'theory']):
            curve(ax, i, column(data, 'segments'), column(data, name)*100, ['Pooled', 'Gaussian'][i])
        ax.axhline(95, color=hs.SLATE, ls=':', lw=1)
        ax.set(xlabel='Segments', xscale='log', ylim=(74, 98), yticks=[75, 80, 85, 90, 95])
        ax.set_xticks([7, 15, 63], labels=[7, 15, 63])
        ax.minorticks_off()
    axes[0].set_ylabel('Coverage (%)')
    key_above(f, axes[0])
    save(f, 'spectra', 'Pooling helps most in the sea whose variance changes with time.')

    f, axes = pair()
    for ax, key, title in zip(axes, ['spread', 'coverage'], ['(a) Standard deviation', '(b) Coverage (%)']):
        hs.panel(ax, title)
        for i, method in enumerate(['likelihood', 'logarithms']):
            data = [r for r in rows('slopes') if r['method'] == method and 'with 2 degrees' in r['points']]
            points = [int(r['points'].split()[0]) for r in data]
            curve(ax, i, points, column(data, key)*(100 if key == 'coverage' else 1), method.capitalize())
        ax.set(xlabel='Independent points', xscale='log')
        ax.set_xticks(points, labels=points)
        ax.minorticks_off()
    axes[1].axhline(95, color=hs.SLATE, ls=':', lw=1)
    axes[1].set_ylim(80, 98)
    key_above(f, axes[0])
    save(f, 'slopes', 'With six points both slope estimates miss the true exponent too often.')

    f, ax = plt.subplots(figsize=(hs.WIDTH, 2.6), layout='constrained')
    for j, name in enumerate(['matched', 'corrected', 'plain', 'structure function']):
        key = 'fluctuation of order 1, ' + name if j < 3 else name
        data = [r for r in rows('exponents') if r['samples'] == '10000' and r['estimator'] == key]
        curve(ax, j, column(data, 'H'), column(data, 'error'), name.capitalize())
    ax.set(xlabel='Known exponent  H', ylabel='Root mean square error')
    key_above(f, ax, 4)
    save(f, 'scales', 'Matching the finite-window prediction keeps the error small even for a smooth path.')


def variance():
    f, axes = pair(3)
    for j, ax in enumerate(axes):
        data = [r for r in rows('windows') if float(r['m']) == [1, 9.53][j]]
        L = column(data, 'L')
        hs.panel(ax, ['(a) Independent carrier', '(b) Correlated carrier'][j])
        for i, (name, label) in enumerate([('passage', 'Crossing'), ('best width', 'Best width'),
                                            ('L from the memory', 'Inferred length')]):
            ax.errorbar(np.arange(4)+(i-1)*.17, column(data, name)/L, yerr=column(data, name+' sd')/L,
                        **(hs.series(i) | {'linestyle': 'none'}), elinewidth=1, capsize=2.4, ms=4.5,
                        label=label)
        ax.axhline(1, color=hs.SLATE, ls=':', lw=1)
        ax.set(yscale='log', ylim=(.05, 12), xlabel='Block length L and variance V')
        ax.set_xticks(range(4), [f"{r['L']}\n{r['V']}" for r in data])
        ax.set_yticks([.1, .3, 1, 3, 10], labels=['0.1', '0.3', '1', '3', '10'])
        ax.minorticks_off()
    axes[0].set_ylabel('Time divided by L')
    key_above(f, axes[0], 3)
    save(f, 'variance', 'The bars show one standard deviation across twelve records. The inferred length uses the memory divided by 1 − 1/e.')


def waits():
    t, x, level, start = np.loadtxt(docs/'data/waits.csv', delimiter=',', skiprows=2).T
    f, a = plt.subplots(figsize=(hs.WIDTH, 2.25), layout='constrained')
    a.axvspan(t[start == 1][-1], t[-1], color=hs.SAND, label='Unfinished wait')
    a.axhline(level[0], lw=1, ls='--', color=hs.SLATE, label='Level')
    a.plot(t, x, color=hs.NAVY, marker='o', ms=4, mfc='white', label='Sample')
    a.plot(t[start == 1], x[start == 1], 'D', color=hs.WINE, ms=6, label='Group start')
    a.set(xlabel='Time (s)', ylabel='Height (m)', xticks=t, yticks=[0, 1, 2], ylim=(-.25, 2.4))
    key_above(f, a, 4)
    save(f, 'waits', 'The final wait begins at eight seconds even though its group lasts to ten seconds.')


def laws():
    t, s, exponential, weibull = np.loadtxt(docs/'data/laws.csv', delimiter=',', skiprows=2).T
    f, a = plt.subplots(figsize=(hs.WIDTH, 2.6), layout='constrained')
    a.step(t, s, where='post', color=hs.INK, lw=1.15, label='Observed')
    a.plot(t, exponential, color=hs.NAVY, lw=1.5, label='Exponential')
    a.plot(t, weibull, color=hs.WINE, ls='--', lw=1.5, label='Weibull')
    a.set(xlim=(-.05, 7.07), ylim=(-.04, 1.03), xlabel='Wait (s)', ylabel='Survival probability')
    key_above(f, a, 3)
    save(f, 'laws', 'The empirical survival falls by one sixth at each of the six complete waits.')


def cascades():
    k, wave, energy, q, p = np.loadtxt(docs/'data/cascades.csv', delimiter=',', skiprows=2).T
    assert np.array_equal(-wave.cumsum(), q) and np.array_equal(-energy.cumsum(), p)
    f, (a, b) = plt.subplots(2, 1, figsize=(hs.WIDTH, 4.15), sharex=True, layout='constrained')
    hs.panel(a, '(a) Gain of each shell')
    hs.panel(b, '(b) Flux leaving the inner shells')
    for ax in (a, b):
        ax.axhline(0, color=hs.SLATE, lw=.85)
        ax.set_xticks([0, 1, 4, 8, 12, 16])
    for i, (r, flux, colour, meaning) in enumerate([(wave, q, hs.NAVY, 'Action'),
                                                    (energy, p, hs.WINE, 'Energy')]):
        a.bar(k+(i-.5)*.37, r, width=.35, edgecolor=colour, lw=1,
              color=colour if i == 0 else 'white', hatch='' if i == 0 else '////', label=meaning)
        b.step(k, flux, where='post', lw=2.3-i*.8, linestyle=['-', '--'][i], color=colour)
        select = np.r_[True, np.diff(flux) != 0]
        b.plot(k[select], flux[select], ['o', 's'][i], color=colour, mfc='white', ms=5-i*2)
    a.set(ylim=(-27, 19), ylabel='Transfer', yticks=[-24, -12, 0, 8, 16])
    b.set(ylim=(-11, 19), ylabel='Flux', yticks=[-8, 0, 4, 16], xlim=(-.55, 16.55),
          xlabel='Wavenumber modulus  κ')
    key_above(f, a)
    save(f, 'cascades', 'The source shell at four feeds shells one and sixteen. Both fluxes return to zero.')


def new_tutorials():
    # Tutorial 3: endpoint jump vs matched_ends and high-frequency leakage collapse.
    off, raw_e, clean_e = np.loadtxt(docs/'data/tut_surrogates_ends.csv', delimiter=',', skiprows=2).T
    w_s, s_raw, s_clean, s_true = np.loadtxt(docs/'data/tut_surrogates_spec.csv', delimiter=',', skiprows=2).T
    f, (a, b) = pair(2.75)
    hs.panel(a, '(a) Periodic join across the seam')
    a.axvline(0.5, color=hs.SLATE, ls=':', lw=1.0)
    a.plot(off, raw_e, color=hs.WINE, ls='--', lw=1.3, label='Raw slice')
    a.plot(off, clean_e, color=hs.NAVY, lw=1.4, label='Matched ends')
    a.set(xlim=(-40, 40), ylim=(-3.6, 3.6), xlabel='Sample offset from seam',
          ylabel='Height', xticks=[-40, -20, 0, 20, 40])
    hs.panel(b, '(b) Full-record periodogram')
    b.plot(w_s, s_raw, color=hs.WINE, ls='--', lw=1.25, label='Raw slice')
    b.plot(w_s, s_clean, color=hs.NAVY, lw=1.35, label='Matched ends')
    b.plot(w_s, np.maximum(s_true, 1e-12), color=hs.SLATE, ls=':', lw=1.2, label='True spectrum')
    b.set(yscale='log', xlim=(0.25, 3.1), ylim=(1e-11, 20),
          xlabel='Angular frequency (rad/s)', ylabel='Density',
          xticks=[0.5, 1.0, 1.5, 2.0, 2.5, 3.0])
    b.minorticks_off()
    key_above(f, b, 3)
    save(f, 'tut_surrogates', 'Matching the two ends removes the seam cliff and drops spurious high-frequency leakage by three orders of magnitude.')

    # Tutorial 4: Weibull survival fit vs two-regime mixture breakdown.
    tw, sw, fw, fe = np.loadtxt(docs/'data/tut_laws_weib.csv', delimiter=',', skiprows=2).T
    tm, sm, mw, me, mtail = np.loadtxt(docs/'data/tut_laws_mix.csv', delimiter=',', skiprows=2).T
    f, (a, b) = pair(2.75)
    hs.panel(a, '(a) Single Weibull regime')
    a.step(tw, sw, where='post', color=hs.INK, lw=1.2, label='Empirical')
    a.plot(tw, fw, color=hs.NAVY, lw=1.45, label='Weibull fit')
    a.plot(tw, fe, color=hs.WINE, ls='--', lw=1.35, label='Exponential fit')
    a.set(yscale='log', xlim=(0, 140), ylim=(2e-3, 1.2),
          xlabel='Wait (s)', ylabel='Survival probability',
          xticks=[0, 35, 70, 105, 140])
    a.minorticks_off()
    hs.panel(b, '(b) Two-regime mixture')
    b.axvspan(15, 260, color=hs.SAND, zorder=0)
    b.step(tm, sm, where='post', color=hs.INK, lw=1.2, label='Empirical')
    b.plot(tm, mw, color=hs.NAVY, lw=1.45, label='Weibull fit')
    b.plot(tm, me, color=hs.WINE, ls='--', lw=1.35, label='Exponential fit')
    mask = np.isfinite(mtail)
    b.plot(tm[mask], mtail[mask], color=hs.TEAL, ls='-.', lw=1.5, label='Tail exponential')
    b.set(yscale='log', xlim=(0, 260), ylim=(2e-3, 1.2),
          xlabel='Wait (s)', xticks=[0, 65, 130, 195, 260])
    b.minorticks_off()
    key_above(f, b, 4)
    save(f, 'tut_laws', 'Weibull captures the single clustered sea on the left, but fails the two-regime knee on the right where only the calm tail is exponential.')

    # Tutorial 5: local kurtosis crossing vs log-scale covariance decay.
    ws, kb, kf = np.loadtxt(docs/'data/tut_intermittency_kt.csv', delimiter=',', skiprows=2).T
    lag, cov, th = np.loadtxt(docs/'data/tut_intermittency_mem.csv', delimiter=',', skiprows=2).T
    f, (a, b) = pair(2.75)
    hs.panel(a, '(a) Local kurtosis and window width')
    a.axhline(3.0, color=hs.SLATE, ls=':', lw=1.0)
    a.axvline(100.0, color=hs.SLATE, ls='--', lw=1.0)
    curve(a, 0, ws, kb, 'Bursty sea')
    curve(a, 1, ws, kf, 'Steady FGN')
    a.set(xscale='log', xlim=(3.5, 140), ylim=(1.6, 5.2),
          xlabel='Window width (s)', ylabel='Local kurtosis',
          xticks=[5, 10, 20, 50, 100])
    a.set_xticklabels(['5', '10', '20', '50', '100'])
    a.minorticks_off()
    hs.panel(b, '(b) Log-scale covariance decay')
    a0 = cov[0]
    b.axhline(a0 / np.e, color=hs.SLATE, ls=':', lw=1.0)
    b.axhline(0.0, color=hs.MIST, lw=0.8)
    b.plot(lag, cov, color=hs.NAVY, lw=1.4, label='Measured c(τ)')
    b.plot(lag, th, color=hs.WINE, ls='--', lw=1.35, label='Block theory')
    b.set(xlim=(0, 160), ylim=(-0.04, 0.28),
          xlabel='Lag τ (s)', ylabel='Covariance of log σ',
          xticks=[0, 40, 80, 120, 160])
    handles = a.get_legend_handles_labels()[0] + b.get_legend_handles_labels()[0]
    labels = a.get_legend_handles_labels()[1] + b.get_legend_handles_labels()[1]
    f.legend(handles, labels, loc='outside upper center', ncol=4)
    save(f, 'tut_intermittency', 'Local kurtosis crosses three near 48 s, well below the 100 s block duration, while log-scale covariance tracks the triangular decay.')

    # Tutorial 6: dual-cascade flux plateaus and likelihood vs logarithmic slope bias.
    kap, fq, fp = np.loadtxt(docs/'data/tut_cascades_flux.csv', delimiter=',', skiprows=2).T
    ks, yo, yl, yg, yt = np.loadtxt(docs/'data/tut_cascades_spec.csv', delimiter=',', skiprows=2).T
    f, (a, b) = pair(2.75)
    hs.panel(a, '(a) Dual-cascade outward fluxes')
    a.axvspan(1, 16, color=hs.SAND, alpha=0.55, zorder=0)
    a.axvspan(16, 64, color=hs.SAND, alpha=0.95, zorder=0)
    a.axhline(0, color=hs.SLATE, lw=0.85)
    a.axvline(16, color=hs.SLATE, ls=':', lw=1.0)
    a.step(kap, fq, where='post', color=hs.NAVY, lw=1.6, label='Action flux')
    a.step(kap, fp, where='post', color=hs.WINE, ls='--', lw=1.5, label='Energy flux')
    a.set(xscale='log', xlim=(1, 96), ylim=(-14, 56),
          xlabel='Wavenumber modulus  κ', ylabel='Outward flux',
          xticks=[1, 4, 16, 64], yticks=[-8, 0, 24, 48])
    a.set_xticklabels(['1', '4', '16', '64'])
    a.minorticks_off()
    hs.panel(b, '(b) Likelihood vs log-least-squares fit')
    b.scatter(ks, yo, s=7, facecolors='white', edgecolors=hs.MIST, lw=0.7, zorder=1)
    b.plot(ks, yt, color=hs.SLATE, ls=':', lw=1.2, label='True 3/k')
    b.plot(ks, yl, color=hs.NAVY, lw=1.5, label='Likelihood')
    b.plot(ks, yg, color=hs.WINE, ls='--', lw=1.4, label='Logarithms')
    b.set(xscale='log', yscale='log', xlim=(1, 200), ylim=(1e-3, 12),
          xlabel='Wavenumber  k', ylabel='Spectral density',
          xticks=[1, 10, 100])
    b.set_xticklabels(['1', '10', '100'])
    b.minorticks_off()
    handles = a.get_legend_handles_labels()[0] + b.get_legend_handles_labels()[0]
    labels = a.get_legend_handles_labels()[1] + b.get_legend_handles_labels()[1]
    f.legend(handles, labels, loc='outside upper center', ncol=5)
    save(f, 'tut_cascades', 'Action flows to long waves and energy to short waves on flat plateaus, while logarithmic fitting underestimates spectral amplitude.')

    # Tutorial 7: triad bicoherence slice and space-time free vs bound branches.
    m2, _, b_lock, b_free, b_thr = np.loadtxt(docs/'data/tut_coupling_bi.csv', delimiter=',', skiprows=2).T
    kd, wd, dd = np.loadtxt(docs/'data/tut_coupling_disp.csv', delimiter=',', skiprows=2).T
    f, (a, b) = pair(2.85)
    # Only indices 5, 7 and 12 carry power. Other ratios normalise roundoff.
    hs.panel(a, '(a) Triad at indices 5, 7 and 12')
    locked, independent = (v[m2 == 7].item() for v in (b_lock, b_free))
    assert np.isclose(locked, 1) and round(independent, 3) == .003
    a.axhline(b_thr[0], color=hs.SLATE, ls=':', lw=1.2, label='95% reference')
    for i, (value, colour, mark) in enumerate(((locked, hs.NAVY, 'o'), (independent, hs.WINE, 's'))):
        a.vlines(i, .001, value, color=colour, lw=1.5)
        a.plot(i, value, mark, color=colour, mfc='white', ms=6, mew=1.4)
    a.set(xlim=(-.55, 1.55), ylim=(.001, 1.9), xticks=[0, 1],
          xticklabels=['Locked phases', 'Random phases'],
          ylabel='Squared bicoherence  b²', yscale='log')
    a.set_yticks([.001, .01, .1, 1], ['0.001', '0.01', '0.1', '1'])
    a.minorticks_off()
    hs.panel(b, '(b) Free curve and bound harmonic')
    ks_u, ws_u = np.unique(kd), np.unique(wd)
    z = dd.reshape(len(ws_u), len(ks_u))
    z_norm = np.sqrt(z / z.max())
    mesh = b.pcolormesh(ks_u, ws_u, z_norm, shading='nearest', vmin=0, vmax=1,
                        cmap=hs.DENSITY_COLORMAP, linewidth=0, rasterized=True)
    k_line = np.linspace(0, 8, 200)
    b.plot(k_line, np.sqrt(k_line), color=hs.NAVY, ls='--', lw=1.15, label='Free  ω = √k')
    b.plot(k_line, np.sqrt(2 * k_line), color=hs.WINE, ls=':', lw=1.25, label='Bound  ω = √(2k)')
    b.grid(False)
    b.set(xlim=(0, 8), ylim=(0, 4.8), xlabel='Wavenumber  k (rad/m)',
          ylabel='Angular frequency  ω (rad/s)', xticks=[0, 2, 4, 6, 8],
          yticks=[0, 1, 2, 3, 4])
    hs.colorbar(f, mesh, [b], '√(relative density)', ticks=[0, 0.5, 1])
    handles = a.get_legend_handles_labels()[0] + b.get_legend_handles_labels()[0]
    labels = a.get_legend_handles_labels()[1] + b.get_legend_handles_labels()[1]
    f.legend(handles, labels, loc='outside upper center', ncol=3)
    save(f, 'tut_coupling', 'The excited triad has squared bicoherence 1 with locked phases and 0.003 with random phases. The square root of relative density reveals the bound harmonics.')

    # Tutorial 8: analytical 2D benchmark slopes and directional distributions.
    wb, gd, _, cd, ph, th = np.loadtxt(docs/'data/tut_spatial2d_bench.csv', delimiter=',', skiprows=2).T
    ang, d_beam, d_iso = np.loadtxt(docs/'data/tut_spatial2d_dir.csv', delimiter=',', skiprows=2).T
    f, (a, b) = pair(2.85)
    hs.panel(a, '(a) Analytical spectral slopes')
    a.plot(wb, th, color=hs.SLATE, ls=':', lw=1.25, label='Thermal  ω⁻¹')
    a.plot(wb, cd, color=hs.TEAL, ls='-.', lw=1.35, label='Capillary KZ  ω⁻¹⁷/⁶')
    a.plot(wb, gd, color=hs.NAVY, ls='-', lw=1.45, label='Gravity KZ  ω⁻⁴')
    a.plot(wb, ph, color=hs.WINE, ls='--', lw=1.35, label='Phillips  ω⁻⁵')
    a.set(xscale='log', yscale='log', xlim=(1, 30), ylim=(1e-7, 2.0),
          xlabel='Angular frequency  ω (rad/s)', ylabel='Normalised density',
          xticks=[1, 3, 10, 30], yticks=[1e-6, 1e-4, 1e-2, 1])
    a.set_xticklabels(['1', '3', '10', '30'])
    a.minorticks_off()
    hs.panel(b, '(b) Directional energy distribution')
    ang_w = np.r_[ang, 360.0]
    beam_w = np.r_[d_beam, d_beam[0]]
    iso_w = np.r_[d_iso, d_iso[0]]
    curve(b, 0, ang_w, beam_w, '45° beam', every=3)
    curve(b, 1, ang_w, iso_w, 'Four axes', every=3)
    b.set(xlim=(0, 360), ylim=(-0.08, 3.3), xlabel='Wavevector angle  θ (deg)',
          ylabel='Directional density  D(θ)', xticks=[0, 90, 180, 270, 360])
    handles = a.get_legend_handles_labels()[0] + b.get_legend_handles_labels()[0]
    labels = a.get_legend_handles_labels()[1] + b.get_legend_handles_labels()[1]
    f.legend(handles, labels, loc='outside upper center', ncol=3)
    save(f, 'tut_spatial2d', 'Analytical Kolmogorov-Zakharov, Phillips and thermal slopes separate cleanly on the left, while the aligned 45-degree beam contrasts with the four-axis distribution on the right.')

    # Tutorial 9: mode intensity survival curves and Morlet wavelet intermittency.
    sv, sg, sh, sexp = np.loadtxt(docs/'data/tut_rpa_pdf.csv', delimiter=',', skiprows=2).T
    tw, lim_b, lim_t = np.loadtxt(docs/'data/tut_rpa_lim.csv', delimiter=',', skiprows=2).T
    f, (a, b) = pair(2.8)
    hs.panel(a, '(a) Mode intensity survival')
    mg, mh = sg > 0, sh > 0
    a.plot(sv, sexp, color=hs.SLATE, ls=':', lw=1.25, label='Exponential  e⁻ˢ')
    a.plot(sv[mg], sg[mg], color=hs.NAVY, lw=1.45, label='Circular Gaussian')
    a.plot(sv[mh], sh[mh], color=hs.WINE, ls='--', lw=1.4, label='Heavy-tailed')
    a.set(yscale='log', xlim=(0, 8), ylim=(2e-4, 1.3),
          xlabel='Normalised intensity  s = |a|² / ⟨|a|²⟩',
          ylabel='Survival  P(S > s)', xticks=[0, 2, 4, 6, 8],
          yticks=[1e-3, 1e-2, 1e-1, 1])
    a.minorticks_off()
    hs.panel(b, '(b) Local Morlet wavelet intermittency')
    b.axvline(300, color=hs.SLATE, ls=':', lw=1.0)
    b.plot(tw, lim_t, color=hs.TEAL, ls='-.', lw=1.25, label='Steady tone')
    b.plot(tw, lim_b, color=hs.OCHRE, lw=1.4, label='Localised burst')
    b.set(xlim=(0, 512), ylim=(-0.6, 15.2), xlabel='Time  t',
          ylabel='Local intermittency  LIM(s₀, t)',
          xticks=[0, 100, 200, 300, 400, 500], yticks=[0, 5, 10, 15])
    handles = a.get_legend_handles_labels()[0] + b.get_legend_handles_labels()[0]
    labels = a.get_legend_handles_labels()[1] + b.get_legend_handles_labels()[1]
    f.legend(handles, labels, loc='outside upper center', ncol=5)
    save(f, 'tut_rpa', 'Empirical mode intensity survival separates circular Gaussian from heavy-tailed modes on the left, while local Morlet wavelet intermittency pinpoints the burst at time 300 on the right.')

    # Tutorial 10: self-similar spectral collapse and modulated Hilbert envelope.
    tc, xi, s_res, s_mas = np.loadtxt(docs/'data/tut_nonstationary_collapse.csv', delimiter=',', skiprows=2).T
    te, elev, env = np.loadtxt(docs/'data/tut_nonstationary_env.csv', delimiter=',', skiprows=2).T
    f, (a, b) = pair(2.8)
    hs.panel(a, '(a) Self-similar spectral collapse')
    order = np.argsort(xi)
    a.plot(xi[order], s_mas[order], color=hs.INK, lw=1.2, label='Master  exp(−ξ²)')
    for i, tval in enumerate([1.0, 2.0, 4.0, 8.0]):
        sel = np.isclose(tc, tval)
        style = hs.series(i)
        a.plot(xi[sel][::3], s_res[sel][::3], linestyle='none', marker=style['marker'],
               color=style['color'], mfc='white', ms=4.2, mew=1.0, label=f't = {int(tval)}')
    a.set(xlim=(0, 3.2), ylim=(-0.05, 1.1), xlabel='Rescaled wavenumber  ξ = k tᵇ',
          ylabel='Rescaled spectrum  t⁻ᵃ S(k, t)', xticks=[0, 1, 2, 3],
          yticks=[0, 0.25, 0.5, 0.75, 1.0])
    hs.panel(b, '(b) Wave group and Hilbert envelope')
    b.plot(te, elev, color=hs.MIST, lw=0.9, label='Elevation')
    b.plot(te, env, color=hs.NAVY, lw=1.45, label='Hilbert envelope  ±A(t)')
    b.plot(te, -env, color=hs.NAVY, lw=1.45)
    b.set(xlim=(0, 40), ylim=(-2.0, 2.0), xlabel='Time  t (s)',
          ylabel='Elevation', xticks=[0, 10, 20, 30, 40], yticks=[-2, -1, 0, 1, 2])
    handles = a.get_legend_handles_labels()[0] + b.get_legend_handles_labels()[0]
    labels = a.get_legend_handles_labels()[1] + b.get_legend_handles_labels()[1]
    f.legend(handles, labels, loc='outside upper center', ncol=4)
    save(f, 'tut_nonstationary', 'Four evolving spectra collapse onto a single Gaussian master curve on the left, while the Hilbert envelope bounds the modulated wave group on the right.')

    # Tutorial 11: three-wave charged modulus landscape and protected-zero Lipschitz envelope.
    x3, t3, a3 = np.loadtxt(docs/'data/tut_singularities_3w.csv', delimiter=',', skiprows=2).T
    qp, rbase, rpert, rlo, rhi = np.loadtxt(docs/'data/tut_singularities_prot.csv', delimiter=',', skiprows=2).T
    f, (a, b) = pair(2.85)
    hs.panel(a, '(a) Three-wave modulus and pass')
    xu, tu = np.unique(x3), np.unique(t3)
    Z3 = a3.reshape(len(tu), len(xu))
    mesh = a.pcolormesh(xu, tu, Z3, shading='nearest', vmin=0, vmax=2.4,
                        cmap=hs.DENSITY_COLORMAP, linewidth=0, rasterized=True)
    a.contour(xu, tu, Z3, levels=[0.4], colors=[hs.WINE], linewidths=1.2, linestyles='--')
    # Exact analytical zero locations of 1 + 0.8 cis(x) + 0.6 cis(t) = 0:
    # cos(x) = -0.8, cos(t) = -0.6 => (acos(-0.8), 2pi - acos(-0.6)) and conjugate.
    x_z = np.arccos(-0.8)
    t_z = np.arccos(-0.6)
    a.plot(x_z, 2*np.pi - t_z, 'o', color=hs.NAVY, mfc='white', ms=5.5, mew=1.4, label='Charge +1')
    a.plot(2*np.pi - x_z, t_z, 's', color=hs.WINE, mfc='white', ms=5.5, mew=1.4, label='Charge −1')
    a.set(xlim=(0, 2*np.pi), ylim=(0, 2*np.pi), xlabel='Space  x', ylabel='Phase  t',
          xticks=[0, np.pi, 2*np.pi], yticks=[0, np.pi, 2*np.pi])
    a.set_xticklabels(['0', 'π', '2π'])
    a.set_yticklabels(['0', 'π', '2π'])
    a.set_aspect('equal')
    hs.colorbar(f, mesh, [a], '|ψ| / s', ticks=[0, 0.8, 1.6, 2.4])
    hs.panel(b, '(b) Lipschitz stability envelope')
    b.fill_between(qp, rlo, rhi, step='post', color=hs.SAND, alpha=0.9, label=r'Bounds $R_f(Q \pm \delta)$')
    b.step(qp, rbase, where='post', color=hs.NAVY, lw=1.5, label=r'Original $R_f(Q)$')
    b.step(qp, rpert, where='post', color=hs.WINE, ls='--', lw=1.45, label=r'Perturbed $R_g(Q)$')
    b.set(xlim=(0.05, 0.95), ylim=(-0.3, 9.6), xlabel='Perturbation budget  Q',
          ylabel='Protected zeros', xticks=[0.1, 0.3, 0.5, 0.7, 0.9], yticks=[0, 3, 6, 9])
    handles = a.get_legend_handles_labels()[0] + b.get_legend_handles_labels()[0]
    labels = a.get_legend_handles_labels()[1] + b.get_legend_handles_labels()[1]
    f.legend(handles, labels, loc='outside upper center', ncol=5)
    save(f, 'tut_singularities', 'The three-wave modulus holds two opposite-charge zeros joined across the dashed saddle pass contour at 0.4 on the left, while the perturbed protection curve remains inside the shaded Lipschitz envelope on the right.')

    # Tutorial 12: empirical vs exact Berry-Dennis screening and excursion Euler curve.
    rs, semp, sex, slim = np.loadtxt(docs/'data/tut_zeros_screen.csv', delimiter=',', skiprows=2).T
    qe, eemp, egau, eoff, e4 = np.loadtxt(docs/'data/tut_zeros_euler.csv', delimiter=',', skiprows=2).T
    f, (a, b) = pair(2.85)
    hs.panel(a, '(a) Topological charge screening')
    a.axhline(slim[0], color=hs.SLATE, ls=':', lw=1.1, label='Limit −1/(2π)')
    a.plot(rs, sex, color=hs.NAVY, lw=1.5, label='Berry–Dennis exact')
    a.plot(rs, semp, 'o', color=hs.WINE, mfc='white', ms=4.8, mew=1.25, label='20-run empirical')
    a.set(xlim=(0.2, 4.2), ylim=(-0.185, 0.015), xlabel='Radius  R',
          ylabel='Screening integral', xticks=[1, 2, 3, 4], yticks=[-0.16, -0.12, -0.08, -0.04, 0.0])
    hs.panel(b, '(b) Excursion Euler characteristic')
    b.axhline(0, color=hs.MIST, lw=0.8)
    b.plot(qe, egau, color=hs.NAVY, lw=1.5, label='Gaussian h = 0')
    b.plot(qe, eoff, color=hs.TEAL, ls='-.', lw=1.35, label='Offset h = 1.2')
    b.plot(qe[2:], eemp[2:], 'o', color=hs.WINE, mfc='white', ms=3.8, mew=1.05, markevery=2, label=r'Empirical $\chi(A_Q)$')
    b.set(xlim=(0, 3.5), ylim=(-105, 65), xlabel='Threshold  Q = |ψ| / s',
          ylabel=r'Euler characteristic  $\chi(A_Q)$', xticks=[0, 1, 2, 3], yticks=[-90, -45, 0, 45])
    handles = a.get_legend_handles_labels()[0] + b.get_legend_handles_labels()[0]
    labels = a.get_legend_handles_labels()[1] + b.get_legend_handles_labels()[1]
    f.legend(handles, labels, loc='outside upper center', ncol=3)
    save(f, 'tut_zeros', 'Empirical topological charge screening tracks the exact Berry-Dennis integral to -1/(2pi) on the left, while the excursion Euler characteristic matches both the zero-offset and coherent-offset kinematic curves on the right.')


if __name__ == '__main__':
    numbers = crests()
    tutorials()
    new_tutorials()
    direction()
    errors()
    variance()
    waits()
    laws()
    cascades()
    (docs / 'numbers.json').write_text(json.dumps(numbers, indent=2) + '\n')
