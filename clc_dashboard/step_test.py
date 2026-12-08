"""
Step-test data for the dashboard: reduction fuel flow (input u) and outlet CO2 flux (output y).

Both signals come from the full model export (/modelo in the H5):
  u = red.rfuelFluxIn  [kg/s]
  y = red.rfluxCO2     [mol/m2/s]
Runs without them cannot be used here. The exported F_CO2 is NOT a substitute: it gives a
different CO2 flux.

Change from nominal (dy = y - y_nominal) is only calculated when both runs have exactly the same
reduction time nodes. Nothing is interpolated: a 1% step changes y by less than 1%, so
interpolation error could be larger than the response itself.
"""

from pathlib import Path

import h5py
import numpy as np

import h5_runs

U_KEY, Y_KEY = 'red.rfuelFluxIn', 'red.rfluxCO2'
STEP_TOL = 5e-4       # relative flow change between nodes that counts as a step (0.05%)
COND_TOL = 1e-3       # relative difference allowed in operating conditions (0.1%)
PARAM_TOL = 1e-6      # relative difference allowed in model parameters
BASELINE_TOL = 0.05   # pre-step mismatch allowed, as a fraction of the largest |dy|

_CACHE = {}


def find_steps(t_norm, t_s, u):
    """A step is placed at the first node that has the new flow (the notebook's convention)."""
    steps = []
    for i in range(1, len(u)):
        if u[i - 1] != 0 and abs(u[i] / u[i - 1] - 1) > STEP_TOL:
            steps.append(dict(i=i, t_norm=float(t_norm[i]), t_s=float(t_s[i]),
                              u0=float(u[i - 1]), u1=float(u[i]), du=float(u[i] - u[i - 1]),
                              pct=float((u[i] / u[i - 1] - 1) * 100)))
    return steps


def _signal(M, key):
    """-> (normalized time, values), sorted by time."""
    g = M[key]
    t, v = np.asarray(g['idx_0'][:], dtype=float), np.asarray(g['valor'][:], dtype=float)
    order = np.argsort(t)
    return t[order], v[order]


def _read(path):
    """Everything needed from one run, or None if it does not have both signals."""
    with h5py.File(path, 'r') as f:
        M = f.get('modelo')
        if M is None or U_KEY not in M or Y_KEY not in M or 'red' not in f:
            return None
        t_norm, u = _signal(M, U_KEY)
        t_y, y = _signal(M, Y_KEY)
        if not np.array_equal(t_norm, t_y):
            raise ValueError('Fuel flow and CO2 flux are saved at different time nodes.')
        if not (np.all(np.isfinite(u)) and np.all(np.isfinite(y))):
            raise ValueError('Fuel flow or CO2 flux has missing values.')
        tf = float(f['red/parametros'].attrs['tf'])

        cond = {}
        if 'decisiones' in f:
            for k, v in f['decisiones'].attrs.items():
                if np.ndim(v) == 0 and np.asarray(v).dtype.kind in 'fiu':
                    cond[k] = float(v)
        grids, flows = {}, {}
        for st in ('ox', 'purge', 'red'):
            if st not in f:
                continue
            ax = f[f'{st}/parametros/ejes']
            for a in ('z', 'r', 't'):
                grids[f'{st} {a}'] = np.asarray(ax[a][:], dtype=float)
            if st != 'red':
                flows[st] = np.asarray(f[f'{st}/variables/m_total'][:], dtype=float)
        params = {}
        for k, g in M.items():
            if k != '_sets' and h5_runs._decode(g.attrs.get('tipo', '')) == 'Param' and 'valor' in g:
                v = g['valor'][:]
                if v.dtype.kind in 'fiu':
                    params[k] = np.asarray(v, dtype=float)
        fit = _read_fit(M, t_norm, y, tf)
        times = _read_times(f)
    return dict(t_norm=t_norm, t_s=t_norm * tf, tf=tf, u=u, y=y,
                steps=find_steps(t_norm, t_norm * tf, u),
                cond=cond, grids=grids, flows=flows, params=params, fit=fit, times=times)


def _scalar(M, key):
    if key not in M or 'valor' not in M[key]:
        return None
    v = float(np.ravel(M[key]['valor'][()])[0])
    return v if np.isfinite(v) else None


def _read_fit(M, t_norm, y, tf):
    """FOPDT fit saved with the model (fit runs only): K, tau and theta, plus how well y_pred matches y.
    None if the run has no fit."""
    K, tau, theta = (_scalar(M, k) for k in ('KFOPDT', 'taoFOPDT', 'thetaFOPDT'))
    if K is None or tau is None or theta is None:
        return None
    fit = dict(K=K, tau=tau, theta=theta, tau_s=tau * tf, theta_s=theta * tf,
               objective=_scalar(M, 'obj'), sse=None, r2=None)
    if 'y_pred' in M:
        t_p, y_pred = _signal(M, 'y_pred')
        if np.array_equal(t_p, t_norm) and np.all(np.isfinite(y_pred)):
            sse = float(np.sum((y - y_pred) ** 2))
            sst = float(np.sum((y - y.mean()) ** 2))
            fit.update(sse=sse, r2=1 - sse / sst if sst > 0 else None)  # same formula as TransferFuncOutput
    return fit


def _read_times(f):
    """Solve times the notebook saved: {'total': s, 'stages': {name: s}}, or None for older runs."""
    total = f.attrs.get('solve_time_s')
    if total is None:
        return None
    stages = {k[len('solve_time_'):-len('_s')]: float(v) for k, v in f.attrs.items()
              if k.startswith('solve_time_') and k.endswith('_s') and k != 'solve_time_s'}
    return dict(total=float(total), stages=stages)


def load(path):
    path = Path(path)
    st = path.stat()
    key = (st.st_mtime, st.st_size)
    hit = _CACHE.get(str(path))
    if hit and hit[0] == key:
        return hit[1]
    rec = _read(path)
    if rec is not None:
        info = h5_runs.run_info(path)
        rec.update(name=path.name, date=info['date'], status=info['status'])
    _CACHE[str(path)] = (key, rec)
    return rec


def load_all(runs_dir):
    """-> (usable records, newest first; {file name: error})"""
    recs, errors = [], {}
    for p in Path(runs_dir).glob('*.h5'):
        try:
            rec = load(p)
        except Exception as e:  # e.g. a file that is still being written: retried on the next refresh
            errors[p.name] = f'{type(e).__name__}: {e}'
            continue
        if rec is not None:
            recs.append(rec)
    recs.sort(key=lambda r: (r['date'], r['name']), reverse=True)
    return recs, errors


def _same(a, b, tol):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return a.shape == b.shape and bool(np.allclose(a, b, rtol=tol, atol=1e-12, equal_nan=True))


def same_times(run, nom):
    return _same(run['t_norm'], nom['t_norm'], 1e-9) and _same(run['tf'], nom['tf'], 1e-9)


def differences(run, nom):
    """Everything other than the fuel step that differs between the two runs."""
    out = []
    keys = sorted(set(run['cond']) | set(nom['cond']))
    bad = [k for k in keys if k not in run['cond'] or k not in nom['cond']
           or not _same(run['cond'][k], nom['cond'][k], COND_TOL)]
    if bad:
        out.append('Different operating conditions: ' + ', '.join(bad))
    bad = [st for st in sorted(set(run['flows']) | set(nom['flows']))
           if st not in run['flows'] or st not in nom['flows']
           or not _same(run['flows'][st], nom['flows'][st], COND_TOL)]
    if bad:
        out.append('Different inlet flow during: ' + ', '.join(bad))
    if not _same(run['u'][0], nom['u'][0], COND_TOL):
        out.append('Different starting fuel flow')
    bad = [k for k in sorted(set(run['grids']) | set(nom['grids']))
           if k not in run['grids'] or k not in nom['grids']
           or not _same(run['grids'][k], nom['grids'][k], 1e-9)]
    if bad:
        out.append('Different grid: ' + ', '.join(bad))
    bad = [k for k in sorted(set(run['params']) & set(nom['params']))
           if not _same(run['params'][k], nom['params'][k], PARAM_TOL)]
    if bad:
        out.append('Different model parameters: ' + ', '.join(bad[:6]) + (f' and {len(bad) - 6} more' if len(bad) > 6 else ''))
    return out


def auto_nominal(run, recs):
    """The closest-in-time optimal run with no steps and no differences; None if there is none."""
    ok = [r for r in recs if r['name'] != run['name'] and not r['steps'] and r['status'] == 'optimal'
          and same_times(run, r) and not differences(run, r)]
    when = np.datetime64(run['date'])
    return min(ok, key=lambda r: abs(np.datetime64(r['date']) - when)) if ok else None


def summary(rec):
    return dict(name=rec['name'], date=rec['date'], status=rec['status'],
                nt=len(rec['u']), u0=float(rec['u'][0]), steps=rec['steps'],
                fit=rec['fit'], times=rec['times'])


def _series(rec):
    return dict(summary(rec), tf=rec['tf'], t_norm=rec['t_norm'].tolist(), t_s=rec['t_s'].tolist(),
                u=rec['u'].tolist(), y=rec['y'].tolist())


def compare(run, nom, auto=False):
    """One run with its nominal. dy is None when it cannot be calculated; `notes` says why, and
    also lists anything that makes the comparison less reliable."""
    out = dict(run=_series(run), nominal=None, dy=None, baseline=None, notes=[])
    notes = out['notes']
    if run['status'] != 'optimal':
        notes.append(f"This run did not solve to optimal ({run['status'] or 'no status'}), so don't rely on its values.")
    if not run['steps']:
        notes.append('No fuel-flow step found in this run.')
    if nom is None:
        if auto and run['steps']:
            notes.append('No matching nominal run was found, so the change from nominal is not shown. '
                         'You can choose a nominal run yourself.')
        return out
    if nom['name'] == run['name']:
        notes.append('This is the selected nominal run.')
        return out

    out['nominal'] = _series(nom)
    if nom['status'] != 'optimal':
        notes.append(f"The nominal run did not solve to optimal ({nom['status'] or 'no status'}).")
    if nom['steps']:
        notes.append('The selected nominal run also has fuel-flow steps.')
    notes.extend(differences(run, nom))
    if not same_times(run, nom):
        notes.append(f"Change from nominal not calculated: the reduction time points differ "
                     f"({len(run['u'])} points over {run['tf']:g} s vs {len(nom['u'])} over {nom['tf']:g} s).")
        return out

    dy = run['y'] - nom['y']
    out['dy'] = dy.tolist()
    if run['steps']:
        i = run['steps'][0]['i']
        base, peak = float(np.max(np.abs(dy[:i]))), float(np.max(np.abs(dy)))
        out['baseline'] = base
        if peak > 0 and base > BASELINE_TOL * peak:
            notes.append(f'The runs already differ before the first step (by up to {base:.3g} mol/m²/s), '
                         'so not all of the change comes from the step.')
    return out
