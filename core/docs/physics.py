"""Reproduce the single-site examples in method and models using the installed wheel."""
from math import atan2, pi, sqrt
from time import perf_counter

import numpy as np
import phaseshifts_core as ps

BOHR = 0.529177210544
HA = 27.211386245981
C = 137.035999177
A = 3.615 / BOHR
R = A / (2 * sqrt(2))
CELL = A / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])


def check(name, value, reference, tolerance):
    error = np.max(np.abs(value - reference))
    print(f"{name}: {error:.4g}")
    if not error <= tolerance:
        raise ValueError(f"{name}: {value} versus {reference}")


def copper(atom, radius=R, alpha=2/3):
    return ps.crystal([atom.atom()], CELL, [ps.Site([0, 0, 0], 0, radius)],
                      exchange=alpha, length_unit="bohr")


def phases(solid, energies=(100,), **kwargs):
    energy = solid.energies_hartree(energies, energy_unit="ev")
    return ps.phases(solid.potential(0), energy, 12, energy_unit="hartree", **kwargs)


def gas(n):
    """Energy per electron and potential. Differentiate the correlation numerically."""
    b = (3*pi*pi*n)**(1/3) / C
    eta = np.sqrt(1+b*b)
    a = (b*eta - np.arcsinh(b))/b**2
    v = -(3*n/pi)**(1/3)
    ex, vx = .75*v*(1-1.5*a*a), v*(1-1.5*b*a/eta)

    def correlation(x):
        B, D, t = 3.72744, 12.9352, -.10498
        q = sqrt(4*D-B*B)
        def part(u):
            return (np.log((x-u)**2/(x*x+B*x+D))
                    + 2*(B+2*u)/q*np.arctan(q/(2*x+B)))
        return .0310907*(part(0)-B*t/(t*t+B*t+D)*part(t))

    x = (3/(4*pi*n))**(1/6)
    ec = correlation(x)
    vc = ec-x/6*correlation(x+1e-12j).imag/1e-12
    return ex, vx, ec, vc


def charge(atom):
    """Integrate on log radius, including the Jacobian."""
    r, n = atom.r_bohr, atom.density_per_bohr3
    return r, np.log(r), 4*pi*r**3*n


def atom_checks(cu, hf):
    r, x, w = charge(cu)
    check("N", np.trapezoid(w, x), 29, 2e-7)
    # Coulomb pair energy. Count each concentric shell against the inner ones.
    area = np.diff(x)*(w[1:]+w[:-1])/2
    area[1:-1] = np.diff(x)[1:-1]*(13*(w[1:-2]+w[2:-1])-w[3:]-w[:-3])/24
    inside = np.r_[0, np.cumsum(area)]
    for radius, count in ((.35, 10), (R, 28)):
        enclosed = np.interp(np.log(radius), x, inside)
        print("enclosed", radius, enclosed)
        check("rounded count", enclosed, count, .5)
    check("Hartree", np.trapezoid(w*inside/r, x), cu.summary.coulomb_hartree, 1e-6)
    mask = cu.density_per_bohr3 >= 1e-25
    ex, vx, ec, vc = gas(cu.density_per_bohr3[mask])
    def integral(y):
        return np.trapezoid(w[mask]*y, x[mask])
    band = sum(level.electrons*level.energy_hartree for level in cu.levels)
    s = cu.summary
    print("gas at n=1", gas(1.), "energies", integral(ex), integral(ec), integral(vx+vc))
    print("Cu band, Hartree, xc, total", band, s.coulomb_hartree, s.exchange_correlation_hartree, s.total_hartree)
    check("XC energy", integral(ex+ec), s.exchange_correlation_hartree, 1e-6)
    check("XC potential integral", integral(vx+vc),
          band-s.coulomb_hartree+s.exchange_correlation_hartree-s.total_hartree, 2e-6)
    # Uniform occupations over the magnetic substates. Test the Cu 3d split.
    for d in [a for a in hf.levels if a.l == 2]:
        check("3d population", 10*(d.two_j+1)/10, d.electrons, 1e-14)
    band = sum(level.electrons*level.energy_hartree for level in hf.levels)
    s = hf.summary
    print("HF band, Hartree, exchange, total", band, s.coulomb_hartree, s.exchange_correlation_hartree, s.total_hartree)
    check("HF double count", band-s.coulomb_hartree-s.exchange_correlation_hartree, s.total_hartree, 1e-5)
    # Half the configurations have a 1s pair. J is twice the Hartree
    # energy for a single normalised orbital. Opposite spins do not exchange.
    half = ps.free_atom(2, .5, shells=[(1, 0, 1.5)], model="hartree_fock")
    s = half.summary
    check("pair weight", .5*2*s.coulomb_hartree/1.5**2,
          s.coulomb_hartree+s.exchange_correlation_hartree, 1e-9)
    # Exact 1s solution in a point Coulomb field. A one-electron HF atom has no pair term.
    ion = ps.free_atom(29, 28, shells=[(1, 0, 1)], model="hartree_fock")
    gamma = sqrt(1-(29/C)**2)
    eps = ion.levels[0].energy_hartree
    ratio = -29/(C*(1+gamma))
    # Divide by P before substituting the exact 1s functions.
    r = np.array([.001, .01, .1])
    h = (r*eps+29)/C
    check("Dirac P", gamma-29*r, 1+(h+2*C*r)*ratio, 1e-12)
    check("Dirac Q", (gamma-29*r)*ratio, -ratio-h, 1e-12)
    check("bound energy", -29**2/(1+gamma), ion.levels[0].energy_hartree, 1e-7)
    r, x, w = charge(ion)
    radial = r**(2*gamma+1)*np.exp(-58*r)
    check("1s norm and shape", radial/np.trapezoid(radial, x), w, 1e-6)
    oxide = ps.free_atom(8, -2, sphere_bohr=(2, 2.28))
    r, x, w = charge(oxide)
    print("sphere", oxide.summary.sphere_hartree)
    check("Watson", np.trapezoid(-2*w/np.maximum(r, 2.28), x), oxide.summary.sphere_hartree, 2e-4)


def lattice(cu):
    """Direct sum for the line cut. Integrate each spherical atomic density by shells."""
    r, log_r, w = charge(cu)
    # Midpoint shell sum. Outside a neutral shell its net field vanishes.
    tail = np.cumsum((w*np.gradient(log_r))[::-1])[::-1]
    outer = np.cumsum((w*np.gradient(log_r)/r)[::-1])[::-1]
    def field(d):
        i = np.searchsorted(r, d).clip(max=len(r)-1)
        v = outer[i]-tail[i]/d
        # Local cubic interpolation in log radius avoids bias in the spherical mean.
        j = i.clip(2, len(r)-2)
        t = (np.log(d)-log_r[j-1])/(log_r[j]-log_r[j-1])
        density = cu.density_per_bohr3
        n = (-(t-1)*t*(t-2)*density[j-2] + 3*(t*t-1)*(t-2)*density[j-1]
             - 3*(t+1)*t*(t-2)*density[j] + (t*t-1)*t*density[j+1])/6
        n = np.where(d > r[-1], 0, n)
        return n, v
    h = np.mgrid[-8:10, -8:10, -8:10].reshape(3, -1).T
    points = h[h.sum(axis=1) % 2 == 0]*A/2
    x = np.linspace(1.4, A-1.4, 161)
    n, v = 0., 0.
    for g in np.array_split(points, 20):
        d = np.sqrt((x[:, None]-g[:, 0])**2 + g[:, 1]**2+g[:, 2]**2)
        dn, dv = field(d)
        n += dn.sum(axis=1)
        v += dv.sum(axis=1)
    # Independent angular average at R over shells of equal neighbour distance.
    t, weights = np.polynomial.legendre.leggauss(128)
    ds, counts = np.unique(np.linalg.norm(points, axis=1), return_counts=True)
    edge = 0.
    for d, count in zip(ds, counts):
        distance = np.sqrt(d*d+R*R-2*d*R*t)
        edge += count*(weights @ field(distance)[0])/2
    return x, v-(3*n/pi)**(1/3), edge


def match(curve, energy, k):
    """Independent log-radius Runge-Kutta check for s, using local cubic fits to rV."""
    r = curve.r_bohr
    x, u = np.log(r), r*curve.v_hartree
    p, q = 1., -29/C/(1+sqrt(1-(29/C)**2))
    regular = [p]
    for i in range(len(x)-1):
        j = min(max(0, i-1), len(x)-4)
        coeff = np.polyfit(x[j:j+4]-x[i], u[j:j+4], 3)
        def rhs(t, y):
            a, b = y
            radius = r[i]*np.exp(t)
            h = (radius*energy-np.polyval(coeff, t))/C
            return np.array([a+(h+2*C*radius)*b, -b-h*a])
        step = (x[i+1]-x[i])/8
        y = np.array([p, q])
        for m in range(8):
            t = m*step
            a = rhs(t, y)
            b = rhs(t+step/2, y+a*step/2)
            c = rhs(t+step/2, y+b*step/2)
            d = rhs(t+step, y+c*step)
            y += step/6*(a+2*b+2*c+d)
        p, q = y
        regular.append(p)
    slope = p/R+(energy+2*C*C)*q/C
    print("Q/P, P'/P, kR", q/p, slope/p, k*R)
    # Count interior zeros from the regular solution, then use the
    # exterior derivative to locate the wave within its current half-cycle.
    nodes = np.count_nonzero(np.diff(np.signbit(regular)))
    angle = nodes*pi + atan2(k*p, slope) % pi
    delta = angle - k*R
    check("nodes", nodes, 4, 0)
    check("free nodes", int(k*R/pi), 2, 0)
    print("s phase from nodes", delta, "pi/k", pi/k)
    return delta, np.asarray(regular)/np.hypot(p, slope/k)


def scattering(p, k):
    """Unpolarised differential cross section, including spin flip."""
    l = np.arange(p.l_max+1)
    up, down = p.up_rad[0], p.down_rad[0]
    S = ((l+1)*np.exp(2j*up)+l*np.exp(2j*down))/(2*l+1)
    check("mean", .5*np.angle(S*np.exp(-2j*up))+up, p.mean_rad[0], 1e-14)
    check("coherence", abs(S), p.coherence[0], 1e-14)
    tu, td = (np.exp(2j*np.array([up, down]))-1)/(2j)
    check("t", np.array([tu, td]), np.exp(1j*np.array([up, down]))*np.sin([up, down]), 1e-14)
    print("d wave", up[2], down[2], S[2], abs(S[2]), p.mean_rad[0, 2], tu[2], td[2])
    from numpy.polynomial.legendre import legval, legder, leggauss
    f = lambda x: legval(x, (l+1)*tu+l*td)/k
    g = lambda x: np.sqrt(1-x*x)*legval(x, legder(tu-td))/k
    area = 4*pi/k**2*np.sum((l+1)*np.sin(up)**2+l*np.sin(down)**2)
    intensity = lambda x: abs(f(x))**2+abs(g(x))**2
    x, w = leggauss(32)
    print("90 deg", f(0), g(0), intensity(0), "total", area, "forward", f(1))
    check("integrated", 2*pi*(w@intensity(x)), area, 1e-11)
    check("optical", 4*pi*f(1).imag/k, area, 1e-11)
    # Deliberate omissions in the worked example. Test which errors
    # an optical-theorem comparison can and cannot detect.
    upper_f = legval(x, (l+1)*tu)/k
    upper_g = np.sqrt(1-x*x)*legval(x, legder(tu))/k
    upper_area = 2*pi*(w@(abs(upper_f)**2+abs(upper_g)**2))
    no_flip = 2*pi*(w@abs(f(x))**2)
    print("upper alone, no flip", upper_area, no_flip)
    check("upper optical", upper_area, 4*pi*legval(1, (l+1)*tu).imag/k**2, 1e-11)
    check("upper alone", upper_area, 6.036, .0005)
    check("no flip", no_flip, 9.12715, .000005)
    return intensity


def ion_trial():
    cell = np.array([[3.25, 0, 0], [-1.625, sqrt(3)*1.625, 0], [0, 0, 5.20]])
    sites = [ps.Site(np.array([x, y, z + kind*.382]) @ cell, kind)
             for kind in (0, 1) for x, y, z in [(0, 0, 0), (2/3, 1/3, .5)]]
    oxygen = [ps.free_atom(8), ps.free_atom(8, -2, sphere_bohr=(2, 2.28))]
    ds = []
    for q, atom in zip([0, 2], oxygen):
        s = ps.crystal([ps.free_atom(30, q).atom(), atom.atom()], cell, sites, length_unit="angstrom")
        ds.append(ps.phases(s.potential(2), [4], 2, energy_unit="hartree").mean_rad[0, 2])
    print("ZnO at 4 Ha", ds, "change", ds[1]-ds[0])
    check("ZnO d", np.asarray(ds), np.array([.77792, .66431]), 5e-6)
    return oxygen


def resonance():
    r = np.linspace(.001, 2.3, 100)
    well = ps.Potential(r, np.full_like(r, -20), 2.3, charge=0, length_unit="bohr", energy_unit="hartree")
    return ps.phases(well, [.42], 3, energy_unit="hartree", speed_of_light=10)


def run():
    trials = {}
    for name in ("relativistic", "local", "exchange_only", "hartree_fock"):
        start = perf_counter()
        atom = ps.free_atom(29, model=name)
        print(name, "seconds", round(perf_counter()-start, 3), "iterations", atom.summary.iterations)
        trials[name] = atom
    cu = trials["relativistic"]
    atom_checks(cu, trials["hartree_fock"])
    solid = copper(cu)
    curve = solid.curves(0)
    constant = solid.summary.constant_hartree
    energy = 100/HA-constant
    p = phases(solid)
    k = sqrt(energy*(2+energy/C**2))
    print("A R C E k shift", A, R, constant, energy, k, p.mean_rad[0, 0]/k)
    check("radius", R, copper(cu, radius=0).spheres[0].radius_bohr, 1e-12)
    check("energy", energy, p.energies_hartree[0], 1e-13)
    line, raw, edge = lattice(cu)
    n = curve.density_per_bohr3
    print("edge", edge, n[-1], curve.coulomb_hartree[-1], -(3*n[-1]/pi)**(1/3), curve.v_hartree[-1])
    check("overlap", edge, n[-1], 1e-7)
    check("potential", curve.coulomb_hartree-(3*n/pi)**(1/3)-constant, curve.v_hartree, 1e-8)
    delta, interior = match(curve, energy, k)
    check("matching", delta-2*pi, p.mean_rad[0, 0], 1e-7)
    check("wave at R", interior[-1], np.sin(k*R+p.mean_rad[0, 0]), 1e-7)
    intensity = scattering(p, k)
    results = {name: phases(copper(atom)) for name, atom in trials.items()}
    slater = copper(cu, alpha=1)
    results["Slater"] = phases(slater)
    edge_x = slater.curves(0).v_hartree[-1] + slater.summary.constant_hartree - curve.coulomb_hartree[-1]
    check("Slater", -1.5*(3*n[-1]/pi)**(1/3), edge_x, 1e-12)
    results["smaller"] = phases(copper(cu, radius=.95*R))
    results["outside"] = phases(solid, relativistic_outside=False)
    results["slow"] = phases(solid, speed_of_light=1e6)
    check("exterior", match(curve, energy, sqrt(2*energy))[0]-2*pi, results["outside"].mean_rad[0, 0], 1e-7)
    for name, table in results.items():
        delta = (table.mean_rad[0]-p.mean_rad[0]+pi/2)%pi-pi/2
        print(name, table.mean_rad[0, :4], max(abs(delta)), np.argmax(abs(delta)))
    check("published s example", p.mean_rad[0, 0], 1.41011703, 5e-9)
    check("sensitivity", np.array([np.max(abs(t.mean_rad-p.mean_rad)) for t in results.values()]),
          np.array([0, .001338, .012143, .042937, .225718, .015960, .000410, .048094]), 5.1e-7)
    return trials, solid, line, raw, k, p, results, intensity, ion_trial(), interior


if __name__ == "__main__":
    run()
