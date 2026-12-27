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


def destination(lat, lon, bearing, km):
    """
    The point at a distance from a start point, along the great circle that leaves it in a direction.

    `bearing` is in degrees clockwise from north. With all bearings from 0 to
    360 the points form the circle of equal distance, which the maps draw
    around a coast. Returns the latitude, and the longitude as start longitude
    plus the difference, so that a circle does not jump at 0 or 360.
    """
    p, b, d = np.radians(lat), np.radians(bearing), np.asarray(km) / EARTH_RADIUS_KM
    sin_lat = np.sin(p) * np.cos(d) + np.cos(p) * np.sin(d) * np.cos(b)
    dl = np.arctan2(np.sin(b) * np.sin(d) * np.cos(p), np.cos(d) - np.sin(p) * sin_lat)
    return np.degrees(np.arcsin(np.clip(sin_lat, -1, 1))), lon + np.degrees(dl)


def great_circle(lat1, lon1, lat2, lon2, share):
    """
    Points on the great circles between pairs of points, the way that swell takes.

    `share` holds the parts of the way, from 0 at the first point to 1 at the
    second. Returns latitude and longitude (0 to 360 degrees east) as arrays
    of pairs x shares.
    """
    def vector(lat, lon):
        la, lo = np.radians(lat), np.radians(lon)
        return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], axis=-1)

    a, b = vector(np.atleast_1d(lat1), np.atleast_1d(lon1)), vector(np.atleast_1d(lat2), np.atleast_1d(lon2))
    angle = np.arccos(np.clip((a * b).sum(-1), -1, 1))[:, None]
    share = np.asarray(share, float)[None]
    way = (np.sin((1 - share) * angle)[..., None] * a[:, None] + np.sin(share * angle)[..., None] * b[:, None])
    return np.degrees(np.arctan2(way[..., 2], np.hypot(way[..., 0], way[..., 1]))), \
        np.degrees(np.arctan2(way[..., 1], way[..., 0])) % 360
