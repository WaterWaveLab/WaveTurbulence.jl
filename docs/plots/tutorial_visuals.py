# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Plot tutorial records once per frame, using the same drawing for print and motion."""
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import NullLocator

from anim_helper import fig_to_rgb, save_gif
from style import docs, hs, np, plt, save


def data(name):
    return np.loadtxt(docs / 'data' / f'{name}.csv', skiprows=2, delimiter=',').T


def pen(i, marker=False):
    style = hs.series(i)
    if not marker:
        style['marker'] = 'None'
    return style


def key(label, i, marker=False):
    return Line2D([], [], label=label, **pen(i, marker))


def dot(ax, x, y, i, size=4):
    x, y = np.broadcast_arrays(x, y)
    ax.plot(x, y, **dict(pen(i, True), linestyle='none'), ms=size, mew=1.05, zorder=5)


def plot(rows=1, cols=1, height=2.25, **kw):
    return plt.subplots(rows, cols, figsize=(hs.WIDTH, height), layout='constrained', **kw)


def legend(fig, handles):
    fig.legend(handles=handles, loc='outside upper center', ncol=len(handles))


def cursor(ax, x):
    ax.axvline(x, color=hs.OCHRE, lw=1, ls=hs.DASHES[3], zorder=1)


def movie(name, description, n, picks, stamp, draw, handles, *, rows=1, periodic=False,
          field=False):
    """The website has one time stamp. The manual uses the same indices as column titles."""
    assert 36 <= n <= 56 and len(picks) in (3, 4) and max(picks) < n
    # Keep the upper right corner clear for the reader's play/stop button.
    fig, axes = plt.subplots(1 if field else rows, 2 if field else 1, squeeze=False,
                             figsize=(hs.WIDTH, 2.86 if field else (3.22 if rows == 2 else 2.95)),
                             dpi=150, layout='none')
    fig.patch.set_facecolor(hs.PAPER)
    fig.subplots_adjust(left=.122, right=.96, top=.715 if not field else .70, bottom=.18, hspace=.38, wspace=.48)
    label = fig.text(.033, .876, '', ha='left', va='center', color=hs.NAVY,
                     bbox=dict(boxstyle='round,pad=.32', fc=hs.PAPER, ec=hs.MIST, lw=.7))
    if handles:
        fig.legend(handles=handles, ncol=len(handles), loc='center right',
                   bbox_to_anchor=(.605, .876), columnspacing=.8, handlelength=1.55,
                   handletextpad=.44, borderaxespad=0)
    frames = []
    for i in range(n):
        for ax in axes.flat:
            ax.clear()
            ax.set_facecolor(hs.PAPER)
        label.set_text(stamp(i))
        draw(axes.ravel(), i, False)
        collisions = hs.check_overlaps(fig)
        if collisions:
            raise ValueError(f'{name}, frame {i}: {collisions}')
        bounds = fig.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.dpi_scale_trans)
        if not all(fig.bbox.contains(*p) for p in bounds.get_points()):
            raise ValueError(f'{name}, frame {i} exceeds canvas: {bounds.bounds}')
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    path = save_gif(frames, docs / 'figures' / f'{name}.gif', fps=16,
                    end_hold_ms=0 if periodic else 500,
                    max_colors=112 if field else 64, dither=field)
    print(f'{name}: {n} frames, {path.stat().st_size:,} bytes', flush=True)
    if path.stat().st_size >= 650_000:
        raise ValueError(f'{name} exceeds the GIF size limit')

    fig, grid = plot(rows, len(picks), height=4.45 if field else (3.48 if rows == 2 else 2.6),
                     squeeze=False, sharey='row')
    for col, i in enumerate(picks):
        axes = grid[:, col]
        draw(axes, i, True)
        axes[0].set_title(stamp(i), color=hs.NAVY, pad=5)
        for ax in axes:
            if col:
                ax.set_ylabel('')
            if col != len(picks)//2 and not field:
                ax.set_xlabel('')
    if handles:
        # The play control is about 115 by 27 CSS pixels, even on a phone.
        # Leave space above the third title when the picture is 290 pixels wide.
        fig.legend(handles=handles, loc='outside upper left', ncol=len(handles),
                   borderpad=1.95, columnspacing=1, handlelength=1.7, handletextpad=.5)
    save(fig, name, description)


def gauge():
    start, stop, complete = data('gauge_clock')
    fig, ax = plot(height=2.05)
    ax.axvspan(0, start[0], fc=hs.SAND)
    for x, y, done in zip(start, stop, complete):
        color = hs.NAVY if done else hs.WINE
        ax.fill_between([x, y], [0, y-x], color=color, alpha=.09)
        ax.plot([x, y], [0, y-x], **pen(0 if done else 1))
        dot(ax, x, 0, 2)
        dot(ax, y, y-x, 0 if done else 1, 5)
    ax.set(xlim=(0, 11.2), ylim=(-.28, 5), xticks=[0, 1, 3, 5.5, 7, 9, 11],
           yticks=[0, 2, 3.5, 4.5], xlabel='Gauge time (s)', ylabel='Time since burst (s)')
    legend(fig, [Patch(fc=hs.SAND, label='No start yet'), key('Complete wait', 0, True),
                 key('Unfinished wait', 1, True)])
    save(fig, 'gauge_clock', 'The clock restarts at 1, 5.5 and 9 seconds. The two complete '
         'waits last 4.5 and 3.5 seconds, followed by two seconds of observation.')

    t, y, _, burst = data('gauge')
    time, high, rises, groups = data('gauge_counts')
    assert (high[-1], rises[-1], groups[-1]) == (7, 4, 3)
    starts = t[burst == 1]
    crossings = time[np.diff(rises, prepend=0) > 0]

    def draw(axes, i, small):
        a, b = axes
        now = time[i]
        x = time[:i+1]
        z = np.interp(x, t, y)
        a.fill_between(x, z, color=hs.TEAL, alpha=.12)
        a.axhline(1, **pen(1), lw=1)
        a.plot(x, z, **pen(0))
        mask = (t <= now) & (y > 1)
        dot(a, t[mask], y[mask], 0, 3.3)
        dot(a, crossings[crossings <= now], 1, 1)
        dot(a, starts[starts <= now], 2.55, 2)
        a.set(ylim=(-.18, 2.92), yticks=[0, 1, 2], ylabel='Height (m)')
        for j, count in enumerate((high, rises, groups)):
            # Each crossing lies midway between readings on this particular trace.
            b.step(x, count[:i+1], where='post', **pen(j), lw=1.5)
            dot(b, now, count[i], j)
        b.set(ylim=(-.55, 7.7), yticks=[0, 3, 7], ylabel='Count', xlabel='Gauge time (s)')
        for ax in axes:
            ax.set(xlim=(-.25, 11.25), xticks=[0, 5, 11] if small else [0, 2, 4, 6, 8, 11])
            cursor(ax, now)
        a.tick_params(labelbottom=False)

    movie('gauge_count', 'A moving clock counts seven high readings, four upward crossings '
          'and three bursts in eleven seconds.', len(time), (10, 24, 44),
          lambda i: f'{time[i]:g} s', draw,
          [key(s, j, True) for j, s in enumerate(('High', 'Rises', 'Bursts'))], rows=2)


def travel():
    x, t, east, west = data('travel')
    dx, dt = x[1], t[32]
    assert np.allclose(east, np.cos(4*x - 2*t)) and np.allclose(west, np.cos(-4*x - 2*t))
    xx = np.linspace(0, np.pi, 257)
    fig, ax = plot(height=2.18)
    ax.axhline(0, color=hs.MIST, lw=.75)
    for j, y in enumerate((east, west)):
        sl = slice(4*32, 4*32+17)
        ax.plot(xx, np.cos((-1)**j * 4*xx - 2*t[sl][0]), **pen(j))
        dot(ax, x[sl], y[sl], j, 3.5)
    ax.set(xlim=(-.05, np.pi+.05), ylim=(-1.23, 1.23), ylabel='Height (m)', xlabel='Position (m)',
           xticks=np.arange(5)*np.pi/4, xticklabels=['0', 'π/4', 'π/2', '3π/4', 'π'])
    legend(fig, [key('Eastward', 0, True), key('Westward', 1, True)])
    save(fig, 'travel_gauge', 'At one quarter period the two waves read zero at the origin '
         'and have opposite signs between neighbouring nodes.')

    def draw(axes, i, small):
        ax, = axes
        time = i*dt
        right, left = np.cos(4*xx - 2*time), np.cos(-4*xx - (2/3)*time)
        ax.axhline(0, color=hs.MIST, lw=.8)
        ax.plot(xx, right, **pen(0), lw=1.8)
        ax.plot(xx, left, **pen(1), lw=1.2)
        if i % 12 == 0:
            assert np.allclose(right, left)
            dot(ax, xx[::16], right[::16], 2, 3 if small else 4.5)
        else:
            for j, pos in enumerate((time/2, -time/6)):
                dot(ax, (pos % (np.pi/2)) + np.arange(2)*np.pi/2, 1, j)
        ax.set(xlim=(-dx/3, np.pi+dx/3), ylim=(-1.23, 1.28), ylabel='Height (m)',
               xlabel='Position (m)', xticks=[0, np.pi/2, np.pi], xticklabels=['0', 'π/2', 'π'])

    movie('travel_alias', 'The fast eastward and slow westward crests coincide at every '
          'twelfth snapshot and separate between snapshots.', 48, (0, 6, 12),
          lambda i: f'{i*dt:.2f} s', draw, [key('East', 0, True), key('Slow west', 1, True),
          Line2D([], [], label='Saved', **dict(pen(2, True), linestyle='none'))], periodic=True)


def surrogates():
    t, linear, sharp, sensor, iaaft = data('sensor')
    fig, ax = plot(height=2.1)
    ax.fill_between(t, linear, sharp, color=hs.OCHRE, alpha=.24)
    ax.plot(t, linear, **pen(0))
    ax.plot(t, sharp, **pen(1))
    ax.set(xlim=(0, 40), ylim=(-1.55, 1.7), xlabel='Time (s)', ylabel='Elevation')
    legend(fig, [key('Linear sea', 0), key('Sharpened crests', 1)])
    save(fig, 'sensor_crests', 'The same quadratic correction lifts crests and makes troughs '
         'shallower in the first forty seconds of the synthetic sea.')

    offset, raw, matched = data('tut_surrogates_ends')

    def draw(axes, i, small):
        a, b = axes
        # Two distinct comparisons, in sample order. The join is between offsets 0 and 1.
        for ax, x, reference, comparison, series in (
                (a, t[:80], sensor[:80], iaaft[:80], 0), (b, offset, raw, matched, 1)):
            j = 2*i+1
            ax.plot(x, reference, **pen(series), lw=1.05)
            ax.plot(x[:j+1], comparison[:j+1], **pen(1-series))
            dot(ax, x[j], comparison[j], 1-series)
            cursor(ax, x[j])
        a.set(xlim=(-1, 41), ylim=(.35, 2.1), xticks=[0, 20, 40], ylabel='Sensor',
              yticks=[.5, 1, 2])
        b.axvline(.5, color=hs.SLATE, ls=':', lw=1)
        b.set(xlim=(-41, 42), ylim=(-3, 3), xticks=[-39, 0, 40], ylabel='Seam',
              yticks=[-2, 0, 2], xlabel='Sample offset from last reading')
        a.set_xticks([0, 20, 40], ['0 s', '20 s', '40 s'])

    movie('sensor_join', 'The sensor and its first iterated surrogate differ in phase. '
          'Across the join, matching removes the raw jump between offsets zero and one.',
          40, (12, 20, 39), lambda i: f'Sample {2*i+2}', draw,
          [key('Sensor / trimmed', 0), key('IAAFT / raw', 1)], rows=2)


def laws():
    wait, arrivals = data('arrivals')
    fig, ax = plot(height=2.18)
    ix = np.arange(1, 25)
    ax.vlines(ix, .3, wait[:24], color=hs.NAVY, lw=.9)
    dot(ax, ix, wait[:24], 0, 4.7)
    ax.axhline(10, **pen(1), lw=1)
    ax.set(yscale='log', ylim=(.3, 120), xlim=(0, 25), xticks=[1, 5, 10, 15, 20, 24],
           xlabel='Return number', ylabel='Wait (s)')
    ax.set_yticks([.5, 1, 3, 10, 30, 100], ['0.5', '1', '3', '10', '30', '100'])
    ax.yaxis.set_minor_locator(NullLocator())
    save(fig, 'wait_order', 'The first 24 independent waiting times in draw order range from '
         'about half a second to more than eighty seconds. The dashed line is the scale of ten seconds.')

    def draw(axes, i, small):
        ax, = axes
        now = i*5
        events = arrivals[arrivals <= now]
        count = len(events)
        # The long horizontal parts are real exposure with no returns.
        xx = np.r_[0, events, now]
        yy = np.r_[0, np.arange(1, count+1), count]
        ax.step(xx, yy, where='post', **pen(0), lw=1.5)
        ax.fill_between(xx, yy, step='post', color=hs.TEAL, alpha=.09)
        ax.vlines(events, -2.7, -1, color=hs.WINE, lw=1)
        cursor(ax, now)
        dot(ax, now, count, 0, 5)
        ax.set(xlim=(-5, 255), ylim=(-3.1, 24), yticks=[0, 10, 20],
               xticks=[0, 125, 250] if small else np.arange(0, 251, 50),
               xlabel='Time (s)', ylabel='Returns')

    movie('wait_clusters', 'The running count rises in steps at the return times. Tight groups '
          'of ticks alternate with long plateaus, including the last open interval.',
          51, (20, 31, 50), lambda i: f'{i*5} s', draw,
          [key('Count', 0, True), Line2D([], [], color=hs.WINE, ls='none', marker='|',
                                        ms=9, label='Arrivals')])


def intermittency():
    t, carrier, rec, variance = data('carrier')
    start, stop, measured = data('moving_variance')
    centers = (start+stop)/2
    fig, axes = plot(2, height=2.55, sharex=True, sharey=True)
    for ax, y, label in zip(axes, (carrier, rec), ('Carrier', 'Scaled')):
        for left in (0, 200, 400):
            ax.axvspan(left, left+100, color=hs.SAND, alpha=.6)
        ax.plot(t, y, color=hs.NAVY, lw=.66)
        ax.set(xlim=(0, 600), ylim=(-5, 5), ylabel=label, yticks=[-4, 0, 4])
    axes[-1].set_xlabel('Time (s)')
    save(fig, 'variance_blocks', 'The first six 100-second blocks of the same Gaussian carrier '
         'before and after scaling. The fifth block has the largest multiplier.')

    trials = np.rint(np.linspace(0, len(measured)-1, 49)).astype(int)

    def draw(axes, i, small):
        a, b = axes
        j = trials[i]
        a.plot(t, rec, color=hs.NAVY, lw=.44 if small else .68)
        a.axvspan(start[j], stop[j], color=hs.OCHRE, alpha=.25)
        a.set(ylim=(-5, 5), yticks=[-4, 0, 4], ylabel='Signal')
        a.tick_params(labelbottom=False)
        b.step(t, variance, **pen(1), where='post', lw=1.15)
        b.plot(centers[:j+1], measured[:j+1], **pen(0), lw=1.15)
        dot(b, centers[j], measured[j], 0)
        b.set(ylim=(0, 4), yticks=[0, 2, 4], ylabel='Variance', xlabel='Time (s)')
        for ax in axes:
            ax.set(xlim=(0, 600), xticks=[0, 300, 600] if small else np.arange(0, 601, 100))
            cursor(ax, centers[j])

    movie('variance_scan', 'A sliding estimate follows changes in block variance. It smooths '
          'the abrupt rise at 400 seconds and the fall at 500 seconds.',
          len(trials), (10, 37, 48), lambda i: f'{centers[trials[i]]:g} s', draw,
          [key('Window', 0, True), key('Block variance', 1)], rows=2)


def cascades():
    shell, action, energy = data('shell_gains')
    fig, axes = plot(cols=2, height=2.15)
    for ax, rate, title, color in zip(axes, (action, energy), ('Action', 'Energy'), (hs.NAVY, hs.WINE)):
        assert rate.sum() == 0
        ax.axhline(0, color=hs.SLATE, lw=.8)
        bars = ax.bar(np.arange(3), rate, width=.48, color=color)
        ax.bar_label(bars, labels=[f'{v:+g}' for v in rate], padding=2, fontsize=9.5)
        ax.set(xticks=range(3), xticklabels=shell.astype(int), xlabel='Shell |k|',
               ylabel=f'{title} gain rate', ylim=(1.4*rate.min(), 1.6*rate.max()))
    save(fig, 'shell_exchange', 'Shell 16 gives up 14 units of action and 56 of energy per '
         'unit time. Shells 1 and 64 receive unequal shares of each.')

    k, q, p = data('tut_cascades_flux')
    assert np.allclose(q, -np.sum(action[:, None]*(shell[:, None] <= k), axis=0))
    assert np.allclose(p, -np.sum(energy[:, None]*(shell[:, None] <= k), axis=0))
    elapsed = np.linspace(0, 1, 41)

    def draw(axes, i, small):
        ax, = axes
        # Hold the worked example's transfer rates fixed. Integrate flux, not the spectrum.
        ax.set_xscale('log', base=2)
        ax.axhline(0, color=hs.SLATE, lw=.75)
        for s in shell:
            ax.axvline(s, color=hs.MIST, lw=.75, ls=':')
        for j, rate in enumerate((q, p)):
            y = elapsed[i]*rate / (-action[1] if j == 0 else -energy[1])
            ax.fill_between(k, 0, y, step='post', color=hs.SERIES[j], alpha=.115)
            ax.step(k, y, where='post', **pen(j), lw=1.7)
        ax.set(xlim=(.82, 96), ylim=(-.71, .99), ylabel='Transfer / unit input', xlabel='Shell cut κ',
               yticks=[-.5, 0, .5])
        ticks = [1, 16, 64] if small else [1, 2, 4, 8, 16, 32, 64]
        ax.set_xticks(ticks, [str(t) for t in ticks])
        ax.xaxis.set_minor_locator(NullLocator())

    movie('cascade_fill', 'The accumulated flux divided by one time unit of input reaches '
          'minus four sevenths for long-wave action and six sevenths for short-wave energy.',
          len(elapsed), (10, 24, 40), lambda i: f't = {elapsed[i]:.2f}', draw,
          [key('Action', 0), key('Energy', 1)])


def coupling():
    segment, locked, free, quartet = data('phase_offsets')
    fig, ax = plot(height=2.25)
    dot(ax, segment, free, 1, 3.8)
    ax.plot(segment, locked, **pen(0, True), markevery=4, ms=3.6)
    ax.plot(segment, quartet, **pen(2, True), markevery=(2, 4), ms=3.6)
    ax.set(xlim=(0, 49), ylim=(-3.45, 3.45), yticks=[-3, -1.5, 0, 1.5, 3],
           xticks=[1, 8, 16, 24, 32, 40, 48], xlabel='Segment or snapshot', ylabel='Phase offset (rad)')
    legend(fig, [key('Locked triad', 0, True), key('Locked quartet', 2, True),
                 Line2D([], [], label='Free triad', **dict(pen(1, True), linestyle='none'))])
    save(fig, 'phase_offsets', 'The triad biphase is fixed at minus 0.5 radians and the quartet '
         'triphase at 0.35 radians. The unlocked triad spans nearly the whole circle.')

    u, pair57, mode12, pair25, pair34 = data('locked_modes')

    def draw(axes, i, small):
        # The scan is over time for the triad but over distance for the quartet.
        steps = np.arange(-64, 65)
        offsets = steps / (len(u)-1)
        take = (i*8 + steps) % (len(u)-1)
        for ax, pair, other, label in zip(axes, (pair57, pair25), (mode12, pair34),
                                          ('Triad', 'Quartet')):
            total = pair + other
            ax.axhline(0, color=hs.MIST, lw=.7)
            ax.plot(offsets, total[take], **pen(0), lw=1.15)
            ax.plot(offsets, other[take], **pen(1), lw=1)
            cursor(ax, 0)
            dot(ax, 0, total[i*8], 0)
            dot(ax, 0, other[i*8], 1)
            ax.set(xlim=(-1/6, 1/6), ylim=(-3.75, 3.75), ylabel=label, yticks=[-3, 0, 3])
        axes[0].set_xticks([-.125, 0, .125], ['−8', '0', '8'])
        axes[1].set_xticks([-.125, 0, .125], ['−π/4', '0', 'π/4'])
        axes[1].set_xlabel('Position offset')
    movie('locked_scan', 'A scan across the first 64-sample segment and the first periodic '
          'snapshot shows the locked contributions within each sum of modes.', 48, (6, 24, 39),
          lambda i: f'{100*u[8*i]:.0f} %', draw,
          [key('Full sum', 0, True), key('Mode 12 / pair 3, 4', 1, True)], rows=2, periodic=True)


def plane(ax, z, limit, small=False):
    # Pixel centres belong to the actual periodic samples, including x=y=0.
    h = np.pi/z.shape[0]
    cmap = plt.get_cmap(hs.SIGNED_COLORMAP, 15 if z.shape[0] == 16 else 33)
    grid = np.arange(z.shape[0])*2*h
    image = ax.pcolormesh(grid, grid, z, cmap=cmap, vmin=-limit, vmax=limit,
                          shading='nearest', edgecolors='face', linewidth=.08, antialiased=False)
    ax.set_aspect('equal')
    ticks = [0, np.pi] if small else [0, np.pi, 1.5*np.pi]
    labels = ['0', 'π'] if small else ['0', 'π', '3π/2']
    ax.set(xticks=ticks, xticklabels=labels, yticks=ticks, yticklabels=labels,
           xlabel='x', ylabel='y')
    return image


def spatial2d():
    _, _, beam, cross = data('plane_fields')
    fig, axes = plot(cols=2, height=2.65)
    for ax, z, title in zip(axes, (beam, cross), ('One axis', 'Four axes')):
        image = plane(ax, z.reshape(32, 32), 4)
        ax.set_title(title)
    scale = fig.colorbar(image, ax=axes, label='Elevation', shrink=.8, ticks=[-4, -2, 0, 2, 4])
    scale.solids.set_rasterized(False)
    save(fig, 'plane_fields', 'The 32 by 32 beam and four-axis superposition on a common '
         'signed elevation scale. The beam has parallel crests, the superposition has isolated maxima.')

    t, a, b, c, d = data('plane_modes')
    z = data('plane_movie').T.reshape(len(t), 16, 16)
    θ = np.linspace(0, 2*np.pi, 161)

    def draw(axes, i, small):
        field, spectrum = axes
        plane(field, z[i], 1.6, small)
        spectrum.set_aspect('equal')
        spectrum.axhline(0, color=hs.MIST, lw=.6)
        spectrum.axvline(0, color=hs.MIST, lw=.6)
        for j, (x, y) in enumerate(((a[i], b[i]), (c[i], d[i]))):
            r = np.hypot(x, y)
            spectrum.plot(r*np.cos(θ), r*np.sin(θ), color=hs.MIST, lw=.8)
            spectrum.plot([0, x], [0, y], **pen(j), lw=1.7)
            dot(spectrum, x, y, j, 5)
        spectrum.set(xlim=(-.58, .58), ylim=(-.58, .58), xlabel='Real', ylabel='Imaginary',
                     xticks=[-.5, 0, .5], yticks=[-.5, 0, .5])

    movie('plane_rotation', 'The moving 16 by 16 elevation field and its two positive-index '
          'Fourier coefficients. Their constant radii are 0.5 and 0.3.',
          len(t), (0, 8, 35), lambda i: f't = {t[i]:.1f}', draw,
          [key('Mode (2, 0)', 0, True), key('Mode (3, 4)', 1, True)], rows=2, field=True)


def rpa():
    theta, gauss, heavy, opposite = data('phase_sectors')
    fig, (a, b) = plot(cols=2, height=2.4)
    ix = np.argsort((theta+180) % 360)
    angles = ((theta+180) % 360-180)[ix]
    for j, sample in enumerate((gauss, heavy)):
        a.plot(angles, sample[ix]*100, **pen(j, True), ms=3.4, lw=.95)
    a.axhline(100/24, color=hs.SLATE, ls=':', lw=1)
    b.bar(angles, opposite[ix]*100, color=hs.TEAL, width=15)
    for ax in (a, b):
        ax.set(xlim=(-191, 181), xticks=[-180, -90, 0, 90, 180], xlabel='Phase (degrees)')
    a.set(ylim=(0, 6), ylabel='Share per sector (%)')
    b.set(ylim=(0, 55), ylabel='Share per sector (%)')
    legend(fig, [key('Gaussian', 0, True), key('Heavy tails', 1, True),
                 Patch(fc=hs.TEAL, label='Opposite phases')])
    save(fig, 'phase_sectors', 'The first two ensembles populate all 24 sectors. The third '
         'places half the samples at each of two opposite phases.')

    t, signal, scale = data('packet')
    times, power, _ = data('tut_rpa_lim')
    assert np.array_equal(times, t) and t[np.argmax(power)] == 300
    scan = np.arange(240, 361, 3)
    visible = (t >= 220) & (t <= 380)

    def draw(axes, i, small):
        a, b = axes
        j = scan[i]
        a.axvspan(t[j]-scale[j], t[j]+scale[j], color=hs.OCHRE, alpha=.19)
        a.plot(t[visible], signal[visible], **pen(0), lw=1.1)
        a.set(ylim=(-6, 6), yticks=[-5, 0, 5], ylabel='Signal')
        a.tick_params(labelbottom=False)
        seen = visible & (t <= t[j])
        b.plot(t[seen], power[seen], **pen(1))
        b.fill_between(t[seen], power[seen], color=hs.WINE, alpha=.1)
        b.axhline(1, color=hs.SLATE, lw=.9, ls=':')
        b.set(ylim=(-.4, 15), yticks=[0, 7, 14], ylabel='Relative power', xlabel='Time')
        dot(b, t[j], power[j], 1, 5)
        for ax in axes:
            cursor(ax, t[j])
            ax.set(xlim=(220, 380), xticks=[220, 300, 380] if small else np.arange(220, 381, 20))

    movie('packet_scan', 'At the matched scale the local wavelet power reaches 13.6 times '
          'its mean at time 300. The highlighted band extends one scale either side of the centre.',
          len(scan), (10, 20, 35), lambda i: f't = {t[scan[i]]:g}', draw,
          [key('Wave packet', 0), key('Relative power', 1, True)], rows=2)


def nonstationary():
    t, power, viscous = data('decay')
    fig, ax = plot(height=2.27)
    for i, y in enumerate((power, viscous)):
        ax.semilogy(t, y/y[0], **pen(i, True), ms=3.6)
    ax.set(xlim=(.5, 20.5), xticks=[1, 5, 10, 15, 20], xlabel='Time', ylabel='Energy / initial value')
    hs.grid(ax)
    legend(fig, [key('Shifted power law', 0, True), key('Exponential', 1, True)])
    save(fig, 'decay_laws', 'Both series start at one after normalisation. On a logarithmic '
         'energy axis the exponential stays straight and the power law flattens.')

    times, front, level = data('front')
    k, *profiles = data('front_profiles')

    def draw(axes, i, small):
        ax, = axes
        y = profiles[i]
        ax.fill_between(k, y, color=hs.TEAL, alpha=.13)
        ax.plot(k, y, **pen(0), lw=1.7)
        ax.plot([k[0], front[i], front[i]], [level[i], level[i], 0], **pen(1), lw=1.1)
        dot(ax, front[i], level[i], 1, 5)
        ax.set(xlim=(0, 6), ylim=(0, 1.04), xticks=[0, 2, 4, 6],
               yticks=[0, .5, 1], ylabel='Spectrum', xlabel='Wavenumber k')

    movie('decay_front', 'The synthetic spectrum decays and widens. Its relative threshold '
          'travels from wavenumber 1 to about 2.83 over times one to eight.',
          len(times), (0, 18, 42), lambda i: f't = {times[i]:.2f}', draw,
          [key('Spectrum', 0), key('Front at peak / e', 1, True)])

    level, mean, wait, survival = data('return_curves')
    fig, (a, b) = plot(cols=2, height=2.35, sharey=True)
    # Locate the gap on the union of jump times, with right-continuous steps.
    times = np.unique(wait)
    curves = []
    for j, threshold in enumerate(np.unique(level)):
        mask = level == threshold
        x, y = np.r_[0, wait[mask]], np.r_[1, survival[mask]]
        curves.append(y[np.searchsorted(x, times, side='right')-1])
        for ax, scale in ((a, mean[mask][0]), (b, 1)):
            ax.step(x*scale, y, where='post', **pen(j), label=f'Level {threshold:.1f}')
    gap = np.ptp(curves, axis=0)
    idx = gap.argmax()
    assert round(gap[idx], 3) == .156
    values = np.array(curves)[:, idx]
    b.vlines(times[idx], values.min(), values.max(), color=hs.OCHRE, lw=2)
    for ax in (a, b):
        ax.set(ylim=(-.03, 1.04), yticks=[0, .5, 1])
    a.set(xlim=(0, 240), xlabel='Wait (s)', ylabel='Survival probability')
    b.set(xlim=(0, 4), xlabel='Wait / mean wait')
    legend(fig, [key(f'Level {value:.1f}', i) for i, value in enumerate(np.unique(level))])
    save(fig, 'return_curves', 'The empirical survival curves for three thresholds remain '
         'distinct after rescaling. Their largest vertical gap is 0.156.')


def singularities():
    # Animated 2D vortex-antivortex pair annihilation and re-creation (48 periodic frames).
    frame, times, a_seq, counts, xp, yp, xn, yn = data('vortex_tracks')
    nframes = len(frame)
    Z = data('vortex_movie').T.reshape(nframes, 32, 32)
    grid = np.arange(32) * (2*np.pi / 32)
    # Shift x into [-pi, pi) so annihilation at x = 0 sits cleanly in the centre of the panel.
    Z_sh = np.roll(np.roll(Z, 16, axis=1), 16, axis=2)
    x_sh = grid - np.pi
    def wrap_pi(v):
        return (v + np.pi) % (2*np.pi) - np.pi
    xp_s, yp_s = wrap_pi(xp), wrap_pi(yp)
    xn_s, yn_s = wrap_pi(xn), wrap_pi(yn)

    cmap_v = plt.get_cmap(hs.DENSITY_COLORMAP, 16)
    def draw_vortex(axes, i, small):
        fld, traj = axes
        fld.pcolormesh(x_sh, x_sh, Z_sh[i].T, cmap=cmap_v, vmin=0, vmax=2.6,
                       shading='nearest', edgecolors='face', linewidth=.08, antialiased=False)
        if counts[i] == 2:
            fld.plot(xp_s[i], yp_s[i], 'o', color=hs.NAVY, mfc='white', ms=5.5, mew=1.35, zorder=6)
            fld.plot(xn_s[i], yn_s[i], 's', color=hs.WINE, mfc='white', ms=5.5, mew=1.35, zorder=6)
        fld.set_aspect('equal')
        ticks = [-np.pi, 0, np.pi]
        tlabels = ['−π', '0', 'π']
        fld.set(xlim=(-np.pi, np.pi), ylim=(-np.pi, np.pi),
                xticks=ticks, xticklabels=tlabels, yticks=ticks, yticklabels=tlabels,
                xlabel='x', ylabel='y')
        traj.axhline(0, color=hs.MIST, lw=.8)
        traj.plot(times, xp_s, **pen(0), lw=1.4)
        traj.plot(times, xn_s, **pen(1), lw=1.4)
        cursor(traj, times[i])
        if counts[i] == 2:
            dot(traj, times[i], xp_s[i], 0, 4.8)
            dot(traj, times[i], xn_s[i], 1, 4.8)
        traj.set(xlim=(0, times[-1]), ylim=(-1.5, 1.5),
                 xticks=[0, 4, 8, 12] if small else [0, 3, 6, 9, 12],
                 yticks=[-1, 0, 1], xlabel='Time  t', ylabel='Position  x')

    movie('vortex_tracks', 'Two opposite-charge singularities approach, annihilate into a '
          'zero-free saddle, and re-nucleate across one periodic cycle with zero net charge.',
          nframes, (0, 14, 38), lambda i: f't = {times[i]:.2f}, N = {int(counts[i])}',
          draw_vortex, [key('Charge +1', 0, True), key('Charge −1', 1, True)],
          rows=2, periodic=True, field=True)

    # Static 2-panel figure: space-time crest winding steps + Gaussian probe winding variance.
    _, tw, wind, qcum = data('winding_steps')
    Tp, v_pr, v_as = data('probe_variance')
    fig, (a, b) = plot(cols=2, height=2.55)
    a.step(tw, wind, where='post', **pen(0), lw=1.5)
    a.plot(tw[::4], qcum[::4], 'o', color=hs.WINE, mfc='white', ms=4.2, mew=1.1)
    a.set(xlim=(0, tw[-1]), ylim=(min(wind) - 0.8, max(wind) + 0.8),
          xlabel='Time  t', ylabel='Crest winding  W(t)',
          title='(a) Crest conservation',
          xticks=[0, 1, 2, 3], yticks=np.arange(int(min(wind)), int(max(wind)) + 1))
    b.plot(Tp, v_as, color=hs.SLATE, ls=':', lw=1.2)
    b.plot(Tp, v_pr, **pen(0), lw=1.55)
    b.set(xlim=(0, 10), ylim=(0, 24), xlabel='Horizon  T', ylabel='Winding variance  Var Δ(T)',
          title='(b) Gaussian probe variance',
          xticks=[0, 2, 4, 6, 8, 10], yticks=[0, 8, 16, 24])
    legend(fig, [key('Winding W(t) / exact Var Δ(T)', 0),
                 Line2D([], [], color=hs.WINE, ls='none', marker='o', mfc='white', ms=4.8, mew=1.1,
                        label=r'$W(0) - \sum q_z$'),
                 Line2D([], [], color=hs.SLATE, ls=':', lw=1.2, label='Asymptote (√π ζ(3/2)/2) T')])
    save(fig, 'winding_steps', 'Spatial crest winding jumps balance signed singularities on '
         'every step on the left, while Gaussian probe variance tracks its linear asymptote on the right.')


def zeros():
    # Static 2-panel figure: slow-spectrum Minkowski decomposition + radial flatness cancellation.
    cases, cs, sm, pb, gap = data('local_decomp')
    terms, deltas = data('radial_trap')
    fig, (a, b) = plot(cols=2, height=2.70)
    x_pos = np.arange(4)
    w_bar = 0.34
    hom_vals = [cs[0], sm[0], pb[0], gap[0]]
    rev_vals = [cs[1], sm[1], pb[1], gap[1]]
    a.axhline(0, color=hs.INK, lw=0.7)
    a.bar(x_pos - w_bar/2, hom_vals, width=w_bar, color=hs.NAVY, label='Homogeneous')
    a.bar(x_pos + w_bar/2, rev_vals, width=w_bar, color=hs.WINE, label='Two-patch')
    a.set(xticks=x_pos, xticklabels=['Carrier', 'Shape', 'Cov', 'Net'],
          ylim=(-0.10, 0.06), ylabel='Bandwidth gap  Δd',
          title='(a) Minkowski decomposition',
          yticks=[-0.08, -0.04, 0, 0.04])
    a.legend(loc='lower left', frameon=False, fontsize=8.0, handlelength=1.2)

    t_pos = np.arange(5)
    cols_bar = [hs.WINE, hs.TEAL, hs.OCHRE, hs.PLUM, hs.NAVY]
    b.axhline(0, color=hs.INK, lw=0.7)
    b.bar(t_pos, deltas, width=0.58, color=cols_bar)
    b.set(xticks=t_pos, xticklabels=['Int.', 'Mixed', 'Grad.', 'Jac.', 'Net'],
          ylim=(-0.28, 0.26), ylabel=r'Shift in  $\rho / \rho_G$',
          title='(b) Radial flatness cancellation',
          yticks=[-0.2, -0.1, 0, 0.1, 0.2])
    legend(fig, [Patch(fc=hs.WINE, label='Intensity'),
                 Patch(fc=hs.TEAL, label='Mixed'),
                 Patch(fc=hs.OCHRE, label='Gradient'),
                 Patch(fc=hs.PLUM, label='Jacobian'),
                 Patch(fc=hs.NAVY, label='Net shift')])
    save(fig, 'local_decomp', 'Negative power-bandwidth covariance turns the net bandwidth gap '
         'negative on the two-patch field on the left, while mixed and gradient cumulants cancel '
         'the radial intensity shift on the right.')

    # Animated excursion sweep A_Q = {|ψ| >= Q s} beside live Euler characteristic curve.
    amp = data('excursion_field').T
    q_sw, e_sw, g_sw, b0_sw = data('excursion_curve')
    nframes = len(q_sw)
    grid = np.arange(amp.shape[0]) * (24.0 / amp.shape[0])

    cmap_e = plt.get_cmap(hs.DENSITY_COLORMAP, 16)
    def draw_sweep(axes, i, small):
        fld, crv = axes
        Q = q_sw[i]
        mask = np.where(amp >= Q, amp, np.nan)
        fld.set_facecolor(hs.PAPER)
        fld.pcolormesh(grid, grid, mask.T, cmap=cmap_e, vmin=0, vmax=3.5,
                       shading='nearest', edgecolors='face', linewidth=.08, antialiased=False)
        fld.set_aspect('equal')
        ticks = [0, 12, 24]
        fld.set(xlim=(0, 24), ylim=(0, 24), xticks=ticks, yticks=ticks, xlabel='x', ylabel='y')
        crv.axhline(0, color=hs.MIST, lw=.8)
        crv.plot(q_sw, g_sw, **pen(0), lw=1.45)
        crv.plot(q_sw, e_sw, **pen(1), lw=1.45)
        cursor(crv, Q)
        dot(crv, Q, e_sw[i], 1, 5.2)
        crv.set(xlim=(0, 3.1), ylim=(-104, 62),
                xticks=[0, 1, 2, 3], yticks=[-80, -40, 0, 40],
                xlabel='Threshold  Q', ylabel=r'$\chi(A_Q)$')

    movie('excursion_sweep', 'Sweeping Q turns dark zero holes near Q = 0 into connected '
          'ridges around Q = 1 and isolated bright crests above Q = 2 beside the Euler curve.',
          nframes, (0, 13, 30), lambda i: f'Q = {q_sw[i]:.2f}',
          draw_sweep, [key('Gaussian', 0), key('Empirical', 1, True)],
          rows=2, periodic=False, field=True)


if __name__ == '__main__':
    gauge()
    travel()
    surrogates()
    laws()
    intermittency()
    cascades()
    coupling()
    spatial2d()
    rpa()
    nonstationary()
    singularities()
    zeros()
