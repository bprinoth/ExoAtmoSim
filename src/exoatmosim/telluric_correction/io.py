"""Read extracted CRIRES+ order segments without modifying the input."""
from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class Order:
    detector: int
    segment: str
    wavelength_nm: np.ndarray
    flux: np.ndarray
    sigma: np.ndarray

    @property
    def valid(self):
        return (np.isfinite(self.wavelength_nm) & (self.wavelength_nm > 0)
                & np.isfinite(self.flux) & (self.flux != 0) & np.isfinite(self.sigma) & (self.sigma > 0))

def read_orders(path):
    from astropy.io import fits
    import astropy.units as u
    orders = []
    with fits.open(path, memmap=False) as hdus:
        for detector in (1, 2, 3):
            hdu = hdus[f'CHIP{detector}.INT1']
            for name in hdu.columns.names:
                if not name.endswith('_WL'):
                    continue
                segment = name[:-3]
                unit = hdu.columns[name].unit
                if not unit:
                    raise ValueError(f'Missing wavelength unit: {name}')
                w = (np.array(hdu.data[name], float) * u.Unit(unit)).to_value(u.nm)
                orders.append(Order(detector, segment, w,
                                    np.array(hdu.data[segment+'_SPEC'], float),
                                    np.array(hdu.data[segment+'_ERR'], float)))
    return orders
