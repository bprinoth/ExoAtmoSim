"""Numerical and independent synthetic recovery checks (no external models)."""
import numpy as np
import pytest
from exoatmosim.empirical_stellar import (C,interpolation_matrix,pixel_operator,
    load_datasets,prepare,fit,prediction,response)
from exoatmosim.empirical_synthetic import generate


def test_interpolation_matrix():
    nodes=np.linspace(0,1,13)
    points=np.linspace(.01,.99,32)
    values=np.sin(nodes)
    np.testing.assert_allclose(interpolation_matrix(nodes,points)@values,
                               np.interp(points,nodes,values),atol=1e-14)
    with pytest.raises(ValueError):
        interpolation_matrix(nodes,np.array([-0.01,.5]))


def test_pixel_operator_matches_forward_quadrature():
    x=np.linspace(np.log(2450)-.001,np.log(2450)+.001,3001)
    edges=x[0]+np.linspace(.0002,.0018,301)+.11*np.diff(x).mean()
    dx=np.diff(x).mean()
    R=100000.; shift=.2
    high=1-.25*np.exp(-.5*((x-x.mean())/5e-6)**2)
    width=1/(2.35482*R*dx)
    radius=int(np.ceil(5*width))
    k=np.arange(-radius,radius+1)
    weights=np.exp(-.5*(k/width)**2); weights/=weights.sum()
    blurred=np.convolve(np.pad(high,(radius,radius),mode="edge"),weights,mode="valid")
    integral=np.r_[0.,np.cumsum((blurred[1:]+blurred[:-1])*dx/2)]
    mapped=edges-shift/C
    expected=np.diff(np.interp(mapped,x,integral))/np.diff(mapped)
    P=pixel_operator(x,edges,R,shift)
    np.testing.assert_allclose(P@high,expected,rtol=0,atol=1e-9)
    np.testing.assert_allclose(P@np.ones(len(x)),1.,atol=1e-12)
    centers=(edges[:-1]+edges[1:])/2
    for mode,source in (("center",blurred),("prebroadened",high)):
        P=pixel_operator(x,edges,R,shift,mode,centers)
        np.testing.assert_allclose(P@high,np.interp(np.exp(centers-shift/C),np.exp(x),source),atol=1e-12)


def test_synthetic_empirical_recovery(tmp_path):
    root=tmp_path/"synthetic"
    generate(root,seed=42,exposures_per_night=4,validation_per_night=1)
    data=load_datasets([root/f"night_{i}" for i in (1,2,3)])
    data+=load_datasets([root/"validation"/f"night_{i}" for i in (1,2,3)],True)
    grid=prepare(data,1.)
    star,info,history,baseline=fit(data,grid,iterations=12)
    assert history[-1]<.05*baseline
    assert np.all(np.diff(history)<=1e-4*np.maximum(history[:-1],1.))
    val=[]
    for d in data:
        if not d["validation"]: continue
        A=response(d)
        support=np.asarray(A@(info>.01*info.max())).ravel()
        total=np.asarray(A.sum(axis=1)).ravel()
        covered=np.divide(support,total,out=np.zeros_like(support),where=total>0)>.99
        hold=d["hold"]&covered
        val.extend(((d["y"]-prediction(d,star))/d["sigma"])[hold])
    assert len(val)>100
    assert .7<np.sqrt(np.mean(np.asarray(val)**2))<1.6
    # Truth is read only after the fit; smooth continuum gauge is not fixed.
    with np.load(root/"truth.npz") as f:
        truth=np.interp(np.exp(grid),f["wavelength_nm"],f["flux"])
    good=info>.01*info.max()
    z=(grid-grid.mean())/(np.ptp(grid)/2)
    coef=np.polynomial.chebyshev.chebfit(z[good],np.log(star[good]/truth[good]),2)
    aligned=star/np.exp(np.polynomial.chebyshev.chebval(z,coef))
    assert np.sqrt(np.mean((aligned[good]-truth[good])**2))<.03


def test_oot_guard_rejects_bad_tag(tmp_path):
    root=tmp_path/"synthetic"
    generate(root,exposures_per_night=2,validation_per_night=0)
    path=root/"night_1"/"jax_0000.npz"
    with np.load(path,allow_pickle=False) as f:
        data={k:f[k] for k in f.files}
    data["oot_verified"]=False
    np.savez_compressed(path,**data)
    with pytest.raises(ValueError,match="not an OOT"):
        load_datasets([root/"night_1"],allow_unverified_oot=True)
