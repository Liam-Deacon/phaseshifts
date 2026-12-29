//! Integrals over the space between the spheres. It is divided into one cell per atom by the
//! planes on which |p|^2 - R^2 is equal for two atoms, and each cell into pyramids with the atom
//! at the top. A point of the cell is outside of all spheres if it is outside of the own one.

use crate::gauss::Rule;
use crate::lattice::{cross, dot, length, plus, times, Vector};

/// The side p . normal <= height of a plane, as seen from the atom.
pub(crate) type Plane = (Vector, f64);

/// Pyramid between the atom and the triangle `corner`, `corner` + `a`, `corner` + `b`.
#[derive(Clone, Debug)]
pub(crate) struct Pyramid {
    /// Distance of the atom from the plane of the triangle.
    height: f64,
    corner: Vector,
    a: Vector,
    b: Vector,
}

/// Pyramids of the cell which is inside of all planes, and the distance of its farthest corner.
/// The cell must fit into a sphere with the radius `size`.
pub(crate) fn power_cell(planes: &mut [Plane], size: f64) -> (Vec<Pyramid>, f64) {
    planes.sort_by(|a, b| a.1.total_cmp(&b.1));
    let (mut pyramids, mut farthest) = (vec![], 0.0_f64);
    for (k, &(normal, height)) in planes.iter().enumerate() {
        // A large square on the plane, cut by all others. Its corners go around the normal.
        let axis = if normal[0].abs() < 0.6 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let e = cross(normal, axis);
        let e = times(2.0 * size / length(e), e);
        let f = cross(normal, e);
        let foot = times(height, normal);
        let mut face: Vec<Vector> =
            [(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)].map(|(x, y)| plus(plus(foot, x, e), y, f)).to_vec();
        for (j, &(other, limit)) in planes.iter().enumerate() {
            // Planes behind the farthest corner of the rest cannot cut it.
            if face.len() < 3 || limit > face.iter().map(|p| length(*p)).fold(0.0, f64::max) {
                break;
            }
            let same = dot(normal, other) > 1.0 - 1e-12 && (limit - height).abs() < 1e-10;
            if j < k && same {
                face.clear(); // the face was already found
            } else if j != k && !same {
                cut(&mut face, other, limit);
            }
        }
        if face.len() < 3 {
            continue;
        }
        farthest = face.iter().map(|p| length(*p)).fold(farthest, f64::max);
        // Triangles from the foot of the perpendicular, or from the middle if it is outside.
        let edges: Vec<(Vector, Vector)> = (0..face.len()).map(|i| (face[i], face[(i + 1) % face.len()])).collect();
        let inside = edges.iter().all(|(p, q)| dot(cross(plus(*q, -1.0, *p), plus(foot, -1.0, *p)), normal) > -1e-10);
        let middle = times(1.0 / face.len() as f64, face.iter().fold([0.0; 3], |sum, p| plus(sum, 1.0, *p)));
        let corner = if inside { foot } else { middle };
        for (p, q) in edges {
            let pyramid = Pyramid { height, corner, a: plus(p, -1.0, corner), b: plus(q, -1.0, corner) };
            if pyramid.area() > 1e-13 {
                pyramids.push(pyramid);
            }
        }
    }
    (pyramids, farthest)
}

/// The part of a convex polygon with p . normal <= limit.
fn cut(face: &mut Vec<Vector>, normal: Vector, limit: f64) {
    let above: Vec<f64> = face.iter().map(|p| dot(*p, normal) - limit).collect();
    if above.iter().all(|x| *x <= 0.0) {
        return;
    }
    let mut rest = Vec::with_capacity(face.len() + 1);
    for i in 0..face.len() {
        let next = (i + 1) % face.len();
        if above[i] <= 0.0 {
            rest.push(face[i]);
        }
        if above[i] * above[next] < 0.0 {
            let part = above[i] / (above[i] - above[next]);
            rest.push(plus(face[i], part, plus(face[next], -1.0, face[i])));
        }
    }
    *face = rest;
}

impl Pyramid {
    fn area(&self) -> f64 {
        0.5 * length(cross(self.a, self.b))
    }

    pub fn volume(&self) -> f64 {
        self.height * self.area() / 3.0
    }

    /// The same pyramid in two parts, the longest side of the triangle is divided.
    pub fn halves(&self) -> [Pyramid; 2] {
        let corners = [self.corner, plus(self.corner, 1.0, self.a), plus(self.corner, 1.0, self.b)];
        let side = |i: usize| length(plus(corners[(i + 1) % 3], -1.0, corners[i]));
        let longest = if side(1) >= side(0).max(side(2)) {
            1
        } else if side(0) >= side(2) {
            0
        } else {
            2
        };
        let [p, q, top] = [0, 1, 2].map(|i| corners[(longest + i) % 3]);
        let middle = times(0.5, plus(p, 1.0, q));
        [(p, middle), (middle, q)].map(|(p, q)| Pyramid {
            height: self.height,
            corner: top,
            a: plus(p, -1.0, top),
            b: plus(q, -1.0, top),
        })
    }

    /// Centre and radius of a sphere around the part of the pyramid outside of `radius`.
    pub fn around(&self, radius: f64) -> (Vector, f64) {
        let corners = [self.corner, plus(self.corner, 1.0, self.a), plus(self.corner, 1.0, self.b)];
        let centre = times(0.25, corners.iter().fold([0.0; 3], |sum, p| plus(sum, 1.0, *p)));
        let from_centre = |p: Vector| length(plus(p, -1.0, centre));
        let size = |p: &Vector| from_centre(*p).max(from_centre(times((radius / length(*p)).min(1.0), *p)));
        (centre, corners.iter().map(size).fold(0.0, f64::max))
    }

    /// Volume of the pyramid outside of the sphere around the atom, and the integrals of `f`
    /// over it, with the Gauss points of `rule` in all three directions: s along the outer side of
    /// the triangle, u from its corner to this side, t from the atom to the triangle.
    pub fn outside<const N: usize>(
        &self,
        radius: f64,
        rule: &Rule,
        f: &mut impl FnMut(Vector) -> [f64; N],
    ) -> (f64, [f64; N]) {
        let (mut volume, mut sums) = (0.0, [0.0; N]);
        for (s, weight_s) in rule {
            // p = corner + u edge for u = 0 to 1, without the piece where |p| < radius
            let edge = plus(self.a, *s, plus(self.b, -1.0, self.a));
            let (a, b, c) = (dot(edge, edge), dot(self.corner, edge), dot(self.corner, self.corner) - radius * radius);
            let root = (b * b - a * c).max(0.0).sqrt();
            let clip = |u: f64| u.clamp(0.0, 1.0);
            let (enter, leave) = if root > 0.0 { (clip((-b - root) / a), clip((-b + root) / a)) } else { (1.0, 1.0) };
            for (from, to) in [(0.0, enter), (leave, 1.0)] {
                if !(to > from) {
                    continue;
                }
                for (x, weight_u) in rule {
                    let u = from + (to - from) * x;
                    let p = plus(self.corner, u, edge);
                    let first = (radius / length(p)).min(1.0);
                    let weight =
                        2.0 * self.height * self.area() * weight_s * weight_u * (to - from) * u * (1.0 - first);
                    for (y, weight_t) in rule {
                        let t = first + (1.0 - first) * y;
                        let weight = weight * weight_t * t * t;
                        let values = f(times(t, p));
                        volume += weight;
                        sums.iter_mut().zip(values).for_each(|(sum, value)| *sum += weight * value);
                    }
                }
            }
        }
        (volume, sums)
    }
}
