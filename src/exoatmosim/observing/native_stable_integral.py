"""Stable local integrals of a piecewise cubic on centered log wavelengths."""
import numpy as np

def pixel_average(spl, edges):
    """Average flux from spline of flux*exp(x), x centered log wavelength.

    Split each pixel at spline breakpoints. Integrate each cubic exactly
    around the subinterval midpoint; never subtract global primitives.
    """
    x=spl.x
    a,b=edges[:-1],edges[1:]
    if np.any(b<=a) or a[0]<x[0] or b[-1]>x[-1]:
        raise ValueError("Invalid pixel integration coverage")
    left=np.searchsorted(x,a,side="right")-1
    right=np.searchsorted(x,b,side="left")-1
    j=left[:,None]+np.arange(int(np.max(right-left))+1)
    valid=j<=right[:,None]
    j=np.minimum(j,len(x)-2)
    lo=np.maximum(a[:,None],x[j])
    hi=np.minimum(b[:,None],x[j+1])
    h=np.where(valid,np.maximum(hi-lo,0.),0.)
    m=(lo-x[j])+.5*h
    A,B,C,D=spl.c[:,j]
    area=h*(D+m*(C+m*(B+m*A))+(B+3*A*m)*h*h/12.)
    width=np.exp(a)*np.expm1(b-a)
    return area.sum(axis=1)/width

def edge_derivative(spl,edges,dedges,prediction):
    """Leibniz derivative including linear wavelength pixel normalization."""
    a,b=edges[:-1],edges[1:]
    da,db=dedges[:-1],dedges[1:]
    width=np.exp(a)*np.expm1(b-a)
    # Rewrite numerator as difference of endpoint residual flux times
    # edge derivatives; avoids cancellation against a separate width term.
    fa=spl(a)-prediction*np.exp(a)
    fb=spl(b)-prediction*np.exp(b)
    return (fb*db-fa*da)/width
