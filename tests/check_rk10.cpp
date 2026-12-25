// Automated checks for the vector classes and the adaptive RK10 integrator.
// Build and run with `make test`; exits non-zero on the first failure.
#include "../rk10.h"
#include "../vec.h"

#include <cmath>
#include <cstdio>

using eqm::nvector;
using eqm::T;
using eqm::vector;

static int failures = 0;

static void check(bool ok, const char* what, double got, double want) {
	std::printf("%s %-46s got % .15e want % .15e\n", ok ? "PASS" : "FAIL", what, got, want);
	if (!ok) ++failures;
}

// y' = y for 15 independent components with different rates.
static nvector growth(nvector y, T) {
	for (int i = 0; i < 3; ++i) y[i] = (i + 1) * y[i];
	return y;
}

// Kepler problem in the plane: r'' = -r / |r|^3, packed as (r, v).
static nvector kepler(nvector s, T) {
	vector r, v;
	s >> r >> v;
	nvector ds;
	return ds << v << (-1.0 / std::pow(r.mag(), 3)) * r;
}

static T energy(const vector& r, const vector& v) { return 0.5 * (v * v) - 1.0 / r.mag(); }

int main() {
	// Vector algebra.
	vector x(1, 0, 0), y(0, 1, 0);
	check(((x ^ y) - vector(0, 0, 1)).mag() < 1e-18, "cross product x^y = z", (x ^ y)[2], 1);
	check(std::fabs(vector(3, 4, 0).mag() - 5) < 1e-18, "magnitude of (3,4,0)", vector(3, 4, 0).mag(), 5);

	// Exponential growth against the exact solution.
	nvector y0;
	y0 = y0 << vector(1, 1, 1);
	eqm::rk10 grow(growth, y0, false);
	grow.timestep(0.01);
	grow.seterr(0, 1e-14);
	grow.step(1.0);
	for (int i = 0; i < 3; ++i) {
		T exact = std::exp((T)(i + 1));
		T rel = std::fabs(grow.R()[i] - exact) / exact;
		check(rel < 1e-10, "exp growth, rate (i+1), relative error", rel, 0);
	}

	// One full circular orbit returns to its start and conserves energy.
	vector r(1, 0, 0), v(0, 1, 0);
	nvector s;
	s = s << r << v;
	eqm::rk10 orbit(kepler, s, false);
	orbit.timestep(0.01);
	orbit.seterr(0, 1e-14);
	T e0 = energy(r, v);
	orbit.step(2 * M_PI);
	orbit.R() >> r >> v;
	check((r - vector(1, 0, 0)).mag() < 1e-9, "circular orbit closes after one period", (r - vector(1, 0, 0)).mag(), 0);
	check(std::fabs(energy(r, v) - e0) < 1e-11, "orbit energy drift", energy(r, v) - e0, 0);

	std::printf(failures ? "\n%d check(s) failed\n" : "\nall checks passed\n", failures);
	return failures ? 1 : 0;
}
