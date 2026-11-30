"""Geometry on the sphere."""
import numpy as np

EARTH_RADIUS_KM = 6371.0


def gc_km(lat1, lon1, lat2, lon2):
    """
    Great-circle distance in km between points given in degrees.

    Swell travels along great circles, so this is the distance that the
    travel-time filter compares with the delay of a link. The haversine
    formula is used because it stays accurate for short distances. Longitudes
    may be given as 0 to 360 or as -180 to 180. Inputs broadcast like NumPy
    arrays.
    """
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dl = np.radians(np.asarray(lon2) - np.asarray(lon1))
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(a, 0, 1)))
