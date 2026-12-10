import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from exoatmosim.joint_pixel_plots import plot_exposure_pixels, plot_stellar_pixels


def test_native_pixel_plot(tmp_path,monkeypatch):
    x=np.array([2440.,2440.01,2440.5,2440.51])
    y=np.array([1.,.9,.8,1.])
    sigma=np.array([.01,.02,.03,.04])
    d=dict(wavelength_nm=x,input_flux=y,sigma=sigma,prediction=y,
           stellar=y,telluric=y,continuum=np.ones(4),planet=np.ones(4))
    figures=[]
    close=plt.close
    monkeypatch.setattr(plt,"close",lambda f:figures.append(f))
    plot_exposure_pixels(tmp_path/"exposure.png",d)
    fig=figures[-1]
    for ax in fig.axes:
        for line in ax.lines:
            if len(line.get_xdata())==len(x):
                assert line.get_linestyle()=="None"
    segments=fig.axes[0].containers[0].lines[2][0].get_segments()
    np.testing.assert_allclose([s[1,1]-s[0,1] for s in segments],2*sigma/np.median(y))
    assert (tmp_path/"exposure.png").is_file()
    close(fig)
    plot_stellar_pixels(tmp_path/"star.png",x,y,y,np.array([True,False,True,True]))
    fig=figures[-1]
    assert all(line.get_linestyle()=="None" for line in fig.axes[0].lines)
    close(fig)


def test_planet_panel_sign(tmp_path,monkeypatch):
    x=np.array([2440.,2440.01,2440.5])
    y=np.ones(3)
    planet=np.array([1.000002,1.,.999995])
    d=dict(wavelength_nm=x,input_flux=y,sigma=y*.01,prediction=y,
           stellar=y,telluric=y,continuum=y,planet=planet.copy())
    figures=[]
    close=plt.close
    monkeypatch.setattr(plt,"close",lambda f:figures.append(f))
    for mode,sign in (("absorption",1),("transmission",-1)):
        plot_exposure_pixels(tmp_path/f"{mode}.png",d,
                             planet_component="differential",planet_view=mode)
        fig=figures[-1]
        ax=fig.axes[4]
        np.testing.assert_allclose(ax.lines[0].get_ydata(),sign*1e6*(1-planet))
        assert not ax.yaxis_inverted()
        assert "differential" in ax.get_ylabel().lower()
        assert "Fitted planetary template" in ax.get_title(loc="left")
        np.testing.assert_array_equal(d["planet"],planet)
        close(fig)
