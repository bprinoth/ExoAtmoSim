"""Local diagnostic outputs only; no external communication or data upload."""
import numpy as np
from scipy.interpolate import BSpline

def save_components(J,c,q,d,out,*,ids,status,planet=None,pred=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from pathlib import Path
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    ids=np.asarray(ids,int)
    if pred is None:
        pred=np.stack([J.predict(i,c,q[i]) for i in ids])
    else:
        pred=np.asarray(pred)
        if len(pred)==len(q): pred=pred[ids]
        elif len(pred)!=len(ids): raise ValueError("Prediction rows do not match selected exposures")
    valid=J.g[ids]
    residual=np.where(valid,(J.y[ids]-pred)*J.w[ids],np.nan)
    star_x=np.linspace(J.knots[3],J.knots[-4],3*J.n)
    star=BSpline(J.knots,c,3)(star_x)
    wave=np.exp(J.x)
    # Downsample only the plotted intrinsic grid, not the fit or detector pixels.
    stride=max(1,len(wave)//20000)
    x=J.x[::stride]; wave=wave[::stride]
    nights=np.unique(d["seed"][ids])
    fig,ax=plt.subplots(4,1,figsize=(14,11),layout="constrained")
    fig.suptitle("Component diagnostic | "+status)
    for night in nights:
        ii=ids[d["seed"][ids]==night]
        tell=np.stack([np.exp(-J.tau(i,q[i],x)) for i in ii])
        lo,med,hi=np.percentile(tell,[5,50,95],axis=0)
        line,=ax[0].plot(wave,med,lw=.8,label=f"Night {night}")
        ax[0].fill_between(wave,lo,hi,color=line.get_color(),alpha=.12)
        a=np.exp(q[ii,2]) if J.fit_throughput else np.ones(len(ii))
        ax[3].plot(d["exposure"][ii],a,".",ms=3,label=f"Night {night}")
    ax[0].set(xlabel="Observer-frame vacuum nm",ylabel="Telluric transmission")
    ax[0].legend()
    ax[1].plot(np.exp(star_x),star,lw=.8)
    greville=np.array([J.knots[k+1:k+4].mean() for k in range(J.n)])
    extreme=(c<1.01e-4)|(c>19.99)
    ax[1].scatter(np.exp(greville[extreme]),c[extreme],c="red",s=12,label="Coefficient boundary")
    ax[1].set(xlabel="Stellar rest-frame vacuum nm",ylabel="Relative stellar flux")
    if extreme.any(): ax[1].legend()
    if planet is None:
        ax[2].text(.5,.5,"OOT stage: planet not fitted",ha="center",va="center",transform=ax[2].transAxes)
    else:
        pw,p,se=planet
        ax[2].plot(pw,p,lw=.8)
        if se is not None:
            ax[2].fill_between(pw,p-se,p+se,alpha=.2,label="Local conditional uncertainty")
            ax[2].legend()
        ax[2].set(xlabel="Planet rest-frame vacuum nm",ylabel="Depth relative to mean [ppm]" if J.fit_throughput else "Depth [ppm]")
    ax[3].set(xlabel="Exposure index within night",ylabel="Scalar throughput")
    ax[3].legend()
    fig.savefig(out/"components.png",dpi=150)
    plt.close(fig)
    fig,axes=plt.subplots(len(nights),1,figsize=(13,3*len(nights)),squeeze=False,layout="constrained")
    for a,night in zip(axes[:,0],nights):
        rows=d["seed"][ids]==night
        im=a.imshow(residual[rows],aspect="auto",interpolation="nearest",vmin=-5,vmax=5,cmap="RdBu_r")
        a.set(title=f"Night {night} | {status}",xlabel="Native pixel index",ylabel="Selected exposure index")
        fig.colorbar(im,ax=a,label="(data-model)/effective sigma")
    fig.savefig(out/"detector_residuals.png",dpi=150)
    plt.close(fig)
    np.savez_compressed(out/"component_diagnostics.npz",stellar_knots=J.knots,stellar_coefficients=c,
        log_columns=q[:,:2],log_throughput=q[:,2] if J.fit_throughput else np.zeros(len(q)),
        selected_ids=ids,exposure_seed=d["seed"],source_exposure=d["exposure"],
        detector_edges_nm=J.edges if J.edges.ndim==1 else J.edges[ids],valid=valid,predicted=pred,observed=J.y[ids],standardized_residual=residual,status=status)
