"""Numerical overlap curves at both variance caps and a dense inner-cap survey."""
from fractions import Fraction
from pathlib import Path
import csv
import sys

import numpy as np

folder = Path(__file__).resolve().parent
sys.path.insert(0, str(folder.parent / 'correction' / 'sweep'))
from survey import one, batched

def overlap_grid(depths, slack, overlaps):
    energies = np.asarray(depths, dtype=float)
    params = np.array([one(e, slack) for e in energies])
    rates = params[:, 2]
    states = np.column_stack((energies, energies, params[:, 0], params[:, 1]))
    values = np.zeros((len(energies), len(overlaps)))
    for column, overlap in enumerate(overlaps[1:-1], 1):
        states, pressure = batched(float(overlap), energies, params[:, 5], states)
        values[:, column] = pressure - 2*rates
    values[:, -1] = -rates
    return rates, values

def write_chart(overlaps, observations):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    fig = Figure(figsize=(9.4, 4.6), layout='constrained')
    FigureCanvasAgg(fig)
    axes = fig.subplots(1, 2, sharey=True)
    for ax, (slack, curves) in zip(axes, observations):
        for (depth, delta), color in zip(curves, ('#276C78', '#BA5215', '#66449E')):
            mask = (.54 <= overlaps) & (overlaps <= .98)
            ax.plot(overlaps[mask], delta[mask], color=color, lw=2, label=f'e = {depth:.5f}')
        ax.axhline(0, color='0.25', lw=.85)
        ax.grid(axis='y', alpha=.22)
        ax.set_xlim(.54,.98)
        ax.set_ylim(-.0048,.006)
        ax.set_xlabel(r'Absolute overlap $|q|$')
        ax.set_title(fr'Variance slack $\epsilon={slack:g}$')
    axes[0].set_ylabel(r'Pair excess $R_\epsilon-2J_\epsilon$')
    axes[1].legend(loc='lower left', frameon=False, fontsize=9)
    fig.suptitle('Finite-overlap peak near the variance-cap transition', fontsize=14)
    fig.savefig(folder / 'profiles.png', dpi=170)

def main():
    overlaps = np.r_[np.arange(500) / 500, 1.]
    selected = list(map(Fraction, ('.74492', '.74531', '.75')))
    chart_data = []
    with (folder/'depth-survey.csv').open('w', newline='') as summaries, (folder/'profile-slices.csv').open('w', newline='') as slices:
        sw, pw = csv.writer(summaries), csv.writer(slices)
        sw.writerow(('e','epsilon','J','sampled_q_on_[.1,1]','sampled_2J_minus_R','interior_crest_q','interior_crest_excess'))
        pw.writerow(('e','epsilon','absolute_q','pair_excess'))
        for slack in (0.,.01):
            depths = sorted(set(selected) | {Fraction(i,20000) for i in range(14000,15001)}) if slack else selected
            rates, deltas = overlap_grid(depths, slack, overlaps)
            curves = []
            for depth, J, delta in zip(depths, rates, deltas):
                peak = 50 + np.argmax(delta[50:])
                peaks = np.where((delta[1:-1] >= delta[2:]) & (delta[1:-1] > delta[:-2]))[0]+1
                interior = [index for index in peaks if overlaps[index] >= .1]
                crest = max(interior, key=delta.__getitem__) if interior else None
                sw.writerow((float(depth),slack,J,overlaps[peak],-delta[peak],overlaps[crest] if interior else '',delta[crest] if interior else ''))
                if depth in selected:
                    curves.append((float(depth),delta))
                    pw.writerows((float(depth),slack,q,x) for q,x in zip(overlaps,delta))
            assert len(curves) == 3
            at_79 = np.flatnonzero(overlaps==.79).item()
            at_83 = np.flatnonzero(overlaps==.83).item()
            # Exact contact location and signs come from the independent interval check.
            assert curves[0][1][at_79]<0 and (curves[1][1][at_79]>0) == bool(slack)
            ref = .0050731283106 if slack else .0039876727500
            assert abs(curves[-1][1][at_83]-ref) < 1e-10
            chart_data.append((slack,curves))
            print('slack',slack,'depths',len(depths),'overlaps',len(overlaps),'fixed overlap cross-check',curves[-1][1][at_83])
    write_chart(overlaps,chart_data)

if __name__ == '__main__':
    main()
