// Converts degrees to radians
T toRad(T deg) {
    return deg * PI / (T)180.0;
}

// Calculates the great-circle distance between two points on a sphere.
// p and q represent (longitude, latitude) IN RADIANS. (p.x = lon, p.y = lat)
// r is the radius of the sphere (e.g., Earth's average radius is ~6371.0 km)
T sphericalDist(pt p, pt q, T r) {
    T dlat = sin((q.y - p.y) / (T)2.0);
    T dlon = sin((q.x - p.x) / (T)2.0);
    T h = dlat * dlat + cos(p.y) * cos(q.y) * dlon * dlon;
    T c = (T)2.0 * atan2(sqrt(max((T)0.0, h)), sqrt(max((T)0.0, (T)1.0 - h)));
    return r * c;
}
 // Example: Paris (2.3522 E, 48.8566 N) to New York (-74.0060 W, 40.7128 N)
 //   pt paris = {toRad(2.3522), toRad(48.8566)};
 //   pt ny = {toRad(-74.0060), toRad(40.7128)};
 //   T earth_radius = 6371.0;
// cout << sphericalDist(paris, ny, earth_radius) << "\n";