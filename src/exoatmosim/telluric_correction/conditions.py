"""Measured ESO atmospheric conditions; no silent numerical fallbacks."""
import numpy as np

def measured(header, groups, minimum=0., inclusive=False):
    """Use first available group, averaging valid start/end measurements."""
    for group in groups:
        values={}
        for key in group:
            try:
                v=float(header[key])
            except (KeyError,ValueError,TypeError):
                continue
            if np.isfinite(v) and (v>=minimum if inclusive else v>minimum):
                values[key]=v
        if values:
            return float(np.mean(list(values.values()))),list(values)
    return None,[]

def exposure_conditions(h):
    fields={
        'pwv_mm':(('ESO TEL AMBI IWV START','ESO TEL AMBI IWV END'),
                  ('ESO TEL AMBI IWV',),('ESO TEL AMBI PWV START','ESO TEL AMBI PWV END'),
                  ('ESO TEL AMBI PWV',),('ESO QC PWV',)),
        'pressure_hpa':(('ESO TEL AMBI PRES START','ESO TEL AMBI PRES END'),
                        ('ESO TEL AMBI PRES',)),
        'airmass':(('ESO TEL AIRM START','ESO TEL AIRM END'),),
        'altitude_m':(('ESO TEL GEOELEV',),),
    }
    out={}
    for name,groups in fields.items():
        value,keys=measured(h,groups,minimum=1. if name=='airmass' else 0.,
                            inclusive=name=='airmass')
        out[name]=value
        out[name+'_header_keys']=keys
    return out

def night_value(rows,field,override=None):
    if override is not None:
        if not np.isfinite(override) or override<=0:
            raise ValueError(f'Invalid override for {field}')
        return float(override)
    values=[row[field] for row in rows]
    if any(v is None for v in values):
        raise ValueError(f'Missing valid {field} in {sum(v is None for v in values)}/{len(rows)} exposures; inspect headers or provide explicit override')
    return float(np.median(values))
