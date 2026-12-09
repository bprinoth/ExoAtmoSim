import numpy as np
from exoatmosim.joint_stellar_planet import native_row,solve


def make_rows(injected):
    wave=np.linspace(2440,2441,80)
    star=1-.18*np.exp(-((wave-2440.5)/.04)**2)
    rows=[]
    for i in range(8):
        rest=wave[1:-1]
        delta=-.02*np.exp(-((rest-2440.2-.08*i)/.025)**2) if i>=3 else np.zeros(len(rest))
        y=star[1:-1]*(1+injected*delta)
        d=dict(rest=rest,free=np.array([],int),tau_native=np.zeros((1,len(rest))),
               columns=np.ones(1),airmass=1.,design=np.ones((len(rest),1)),
               scale=1.,y=y,sigma=np.full(len(rest),.002),planet_delta=delta,path=str(i))
        rows.append(native_row(d,wave,np.ones(len(rest),bool)))
    return rows,star


def test_injection_and_null_profile():
    for injected in (0.,1.):
        rows,star=make_rows(injected)
        _,right,_,ok=solve(rows,star,injected,1.,.3,iterations=25)
        assert ok
        _,wrong,_,ok=solve(rows,star,1-injected,1.,.3,iterations=25)
        assert ok
        assert wrong-right>20
