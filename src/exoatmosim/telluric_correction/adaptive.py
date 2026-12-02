"""Adaptive shared atmosphere using local molecular identifiability diagnostics."""
import json
import numpy as np


def consensus(candidates, previous):
    """Robust consensus; cap information weights and reject discordant estimates."""
    eligible=[c for c in candidates if not c['at_bound']
              and c['support_pixels']>=8 and np.isfinite(c['conditional_error'])
              and 0<c['conditional_error']<=.35*c['column']
              and np.isfinite(c['local_robust_rms'])]
    if not eligible:
        return previous, [], 'unconstrained'
    x=np.array([c['column'] for c in eligible])
    e=np.array([max(c['conditional_error'],.05*c['column']) for c in eligible])
    center=np.median(x)
    mad=1.4826*np.median(np.abs(x-center))
    keep=np.abs(x-center)<=np.maximum(3*e,max(3*mad,.1*center))
    selected=[c for c,k in zip(eligible,keep) if k]
    if not selected:
        return previous, [], 'unconstrained'
    x=x[keep]; e=e[keep]
    # Avoid allowing one formally precise order to overwhelm other orders.
    weights=1/e**2
    weights=np.minimum(weights,4*np.median(weights))
    value=float(np.average(x,weights=weights))
    return value,[c['segment'] for c in selected],('single_segment' if len(selected)==1 else 'consensus')


def solve(orders,profile,directory,airmass,exclude,cutoff,continuum_model,
          envelope_weight,envelope_degree,catalog,max_iterations=4,tolerance=.02,
          master_pressure_tolerance_hpa=0.):
    from .full_exposure import key, coverage, find_library, fit_unsaturated
    from .master import read_for_profile
    if max_iterations<2 or not 0<tolerance<1:
        raise ValueError('Adaptive fit requires >=2 iterations and positive tolerance <1')
    datasets=[]
    all_names=set()
    for order in orders:
        name=key(order)
        path=find_library(directory,order,profile,True,catalog=catalog)
        if path is None:
            continue
        lo,hi=coverage(order)
        wave,names,tau,_=read_for_profile(path,lo+.1,hi-.1,profile,master_pressure_tolerance_hpa)
        active=np.any(tau>0,axis=1)
        names=np.asarray(names)[active]; tau=tau[active]
        if not len(names):
            continue
        all_names.update(names.tolist())
        train=order.valid.copy()
        for lo,hi in exclude.get(name,[]):
            train &= ~((order.wavelength_nm>=lo)&(order.wavelength_nm<=hi))
        datasets.append((order,wave,names,tau,train))
    columns={name:1. for name in sorted(all_names)}
    history=[]; previous_selection=None; converged=False
    for iteration in range(max_iterations):
        candidates={name:[] for name in columns}
        errors={}
        resolutions=[]
        for order,wave,names,tau,train in datasets:
            name=key(order)
            initial=np.array([columns[n] for n in names])
            free=np.max(tau,axis=1)*airmass*initial>=.005
            if not free.any():
                continue
            for spacing in (1.,2.,4.,8.):
                try:
                    result=fit_unsaturated(order,wave,tau,airmass=airmass,stage=2,
                        cutoff=cutoff,fit_mask=train,spline_spacing_nm=spacing,
                        spline_penalty=100.,adaptive_anchors=True,robust=True,
                        continuum_model=continuum_model,envelope_weight=envelope_weight,
                        envelope_degree=envelope_degree,initial_columns=initial,
                        free_columns=free,diagnose_columns=True,
                        column_bounds=(np.full(len(names),.25),np.full(len(names),3.)),
                        resolution_bounds=(80000.,130000.))
                    if not result['success'] or not result['outer_converged']:
                        raise RuntimeError('Local atmosphere/continuum did not converge')
                    break
                except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
                    errors[name]=str(exc)
            else:
                continue
            errors.pop(name,None)
            R=float(result['parameters'][len(names)+3]*100000)
            if 80500<R<129500:
                resolutions.append(R)
            for j,d in json.loads(result['column_diagnostics_json']).items():
                d.update(segment=name,resolution=R)
                # Resolution at a boundary is a warning, not proof of failure.
                if not 80500<R<129500:
                    d['conditional_error']*=2
                candidates[names[int(j)]].append(d)
        updated={}; selections={}; status={}
        for name,old in columns.items():
            value,selected,state=consensus(candidates[name],old)
            updated[name]=value; selections[name]=sorted(selected); status[name]=state
        change=max((abs(updated[n]-columns[n])/max(columns[n],1e-12) for n in columns),default=0.)
        # JSON must remain portable; use null for non-finite diagnostics.
        clean={n:[{k:(None if isinstance(v,float) and not np.isfinite(v) else v)
                    for k,v in c.items()} for c in cs] for n,cs in candidates.items()}
        history.append(dict(iteration=iteration+1,columns=updated.copy(),
             selected_segments=selections,status=status,candidates=clean,
             failures=errors,maximum_relative_change=change))
        print(f'Adaptive atmosphere iteration {iteration+1}/{max_iterations}: '
              f'maximum column change {change:.3g}; '
              f'{sum(bool(s) for s in selections.values())}/{len(columns)} constrained',flush=True)
        columns=updated
        if previous_selection==selections and change<tolerance:
            converged=True
            break
        previous_selection=selections
    if not history or not any(history[-1]['selected_segments'].values()):
        raise RuntimeError('Adaptive atmosphere: no reliable molecular constraints; inspect individual fits or use fixed reference')
    return dict(reference='adaptive',continuum_model=continuum_model,columns=columns,
                default_scale=1.,resolution=float(np.median(resolutions)) if resolutions else 100000.,
                outer_converged=converged,iterations=history,
                unconstrained_species=[n for n,s in history[-1]['status'].items() if s=='unconstrained'],
                selection_tolerance=tolerance,max_iterations=max_iterations)
