#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

// Seed and extend track finding on one event's tracker hits (block positions, any particle)
// planes: hit z in um, ascending; returns one hit index per plane, lowest z first; empty = none
// Seeds are pairs on adjacent planes; winner has most planes, then smallest chi2
// road scattering allowance (rad); 5 mrad covers 5 to 7 mm misses seen 1400 mm on
constexpr double kSeedScatterRad = 0.005;

// maxSkip 1 lets a track pass one plane with no hit in the road (inefficient trackers)
inline std::vector<std::size_t> SeedExtend(const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& z, const std::vector<long>& planes, double sigma, int maxSkip = 0){
    const auto planeKey = [&](std::size_t i){return std::lround(z[i] * 1000.0);}; // z in um, as in planes
    std::vector<std::size_t> idx;
    for (std::size_t i = 0; i < z.size(); i++) idx.push_back(i);
    std::stable_sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b){
        const long pa = planeKey(a), pb = planeKey(b);
        if (pa != pb) return pa < pb;
        if (x[a] != x[b]) return x[a] < x[b];
        return y[a] < y[b];
    });
    // the hits left on each plane of the list
    std::vector<std::vector<std::size_t>> on(planes.size());
    for (std::size_t i : idx) {
        const long key = planeKey(i);
        const auto it = std::lower_bound(planes.begin(), planes.end(), key);
        if (it != planes.end() && *it == key) on[it - planes.begin()].push_back(i);
    }
    std::vector<std::size_t> best, cur;
    double bestChi2 = INFINITY;
    for (std::size_t p0 = 0; p0 + 1 < planes.size() && best.empty(); p0++) {
        if (on[p0].empty()) continue; // the first plane that has a hit and a next plane with a hit gives the seeds
        for (std::size_t p1 = p0 + 1; p1 <= p0 + 1 + (std::size_t)maxSkip && p1 < planes.size(); p1++) for (const std::size_t a : on[p0]) for (const std::size_t b : on[p1]) {
            if (z[b] == z[a]) continue;
            cur.assign({a, b});
            // running least squares line x = ax + bx z, y = ay + by z; sums are about the first hit
            double n = 2.0, sz = z[b] - z[a], sx = x[b] - x[a], sy = y[b] - y[a], szz = sz * sz, szx = sz * sx, szy = sz * sy; // the first hit is the origin
            // seed pair distance starts the chi2, else ties pair hits by x rank; only breaks ties
            double chi2 = ((x[b] - x[a]) * (x[b] - x[a]) + (y[b] - y[a]) * (y[b] - y[a])) / (sigma * sigma);
            bool skipped = false; // the last plane was passed with no hit
            for (std::size_t pl = p1 + 1; pl < planes.size(); pl++) {
                const double zc = (on[pl].empty() ? planes[pl] / 1000.0 : z[on[pl].front()]) - z[a];
                const double den = n * szz - sz * sz, bx = (n * szx - sz * sx) / den, by = (n * szy - sz * sy) / den;
                const double px = x[a] + (sx - bx * sz) / n + bx * zc, py = y[a] + (sy - by * sz) / n + by * zc;
                // line prediction variance at zc in hit errors: 1 + 1/n + (zc - mean)^2 / Sxx
                const double zm = sz / n, spread = szz - n * zm * zm;
                const double posErr = 3.0 * sigma * std::sqrt(1.0 + 1.0 / n + (zc - zm) * (zc - zm) / spread);
                const double scatter = kSeedScatterRad * (zc - (z[cur.back()] - z[a])); // the track bends in the material, the line is off by an angle times the distance from the last hit
                const double road = std::sqrt(posErr * posErr + scatter * scatter);
                std::size_t pick = z.size(); double d2Best = road * road;
                for (const std::size_t h : on[pl]) {
                    const double d2 = (x[h] - px) * (x[h] - px) + (y[h] - py) * (y[h] - py);
                    if (d2 < d2Best) {d2Best = d2; pick = h;}
                }
                if (pick == z.size()) { // nothing in the road on this plane: the track ends here, or passes it once when skipping is on
                    if (maxSkip > 0 && !skipped) {skipped = true; continue;}
                    break;
                }
                skipped = false;
                cur.push_back(pick); chi2 += d2Best / (sigma * sigma);
                const double dz = z[pick] - z[a], dx = x[pick] - x[a], dy = y[pick] - y[a];
                n += 1.0; sz += dz; sx += dx; sy += dy; szz += dz * dz; szx += dz * dx; szy += dz * dy;
            }
            if (cur.size() > best.size() || (cur.size() == best.size() && chi2 < bestChi2)) {best = cur; bestChi2 = chi2;}
        }
    }
    return best;
}
