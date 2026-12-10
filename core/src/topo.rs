//! Simplificación y suavizado topológicos de un mapa de zonas (una
//! prescripción).
//!
//! Simplificar o suavizar cada zona por separado (lo que hace Smoothify con
//! cada polígono) deja cuñas sin dosis y zonas superpuestas: dos vecinas
//! rehacen de distinta forma el borde que comparten. Acá el mapa se parte
//! en *bordes* (tramos entre nodos, los vértices donde se juntan tres o más
//! zonas) y cada borde se simplifica o suaviza una sola vez; las dos zonas
//! que lo comparten usan el mismo resultado, así que siguen encajando. Los
//! nodos no se mueven. Los bordes que usa una sola zona (el contorno del
//! lote y los huecos sin dosis) no se tocan.
//!
//! Después se revisa que nada se cruce, que ningún anillo se deforme y que
//! los huecos sigan adentro de su zona; los bordes con problemas se vuelven
//! a rehacer con la mitad de tolerancia, hasta dejarlos como estaban. Un
//! contorno que solo se cruza en algunos lugares (lotes dibujados aparte
//! que se rozan) primero se corta ahí, y se suavizan menos solo esos tramos.

use std::collections::{HashMap, HashSet};

use crate::geom::{self, Polygon, Ring};

pub(crate) mod sieve;

/// Por debajo de esta tolerancia el borde queda como estaba.
const MIN_TOL_M: f64 = 0.1;
/// Un anillo que cambiaría más que esto de área se simplifica menos.
const MAX_RING_AREA_CHANGE: f64 = 0.2;
/// Para reconocer el mismo vértice en dos zonas (1e-9° ≈ 0,1 mm).
const QUANTUM: f64 = 1e9;
/// Tope de vueltas de revisión (en la práctica alcanzan menos de 10).
const MAX_ROUNDS: usize = 64;

/// Un tramo de borde. `closed`: anillo sin nodos (una isla adentro de otra
/// zona), guardado en forma canónica para reconocerlo desde los dos lados.
struct Edge {
    verts: Vec<usize>,
    closed: bool,
    /// Anillos que lo recorren.
    users: Vec<usize>,
}

impl Edge {
    /// Los bordes entre dos zonas: los que se suavizan siempre.
    fn shared(&self) -> bool {
        self.users.len() == 2 && self.users[0] != self.users[1]
    }

    /// Los bordes de una sola zona: el contorno de la capa y los huecos sin
    /// dosis. Se suavizan solo si se pide.
    fn outline(&self) -> bool {
        self.users.len() == 1
    }
}

struct RingTopo {
    feature: usize,
    polygon: usize,
    hole: Option<usize>,
    /// Bordes que lo forman, en orden (borde, recorrido al revés).
    parts: Vec<(usize, bool)>,
    /// Anillo degenerado (menos de 3 vértices distintos): queda tal cual.
    degenerate: bool,
    /// Anillo de área despreciable (un resto de la poligonización): se saca.
    sliver: bool,
    area_m2: f64,
}

/// Por borde, dónde se cruza con otro (puntos en grados).
type Spots = HashMap<usize, Vec<(f64, f64)>>;

struct Topology {
    pts: Vec<(f64, f64)>,
    edges: Vec<Edge>,
    rings: Vec<RingTopo>,
    /// Por polígono: anillo externo y huecos (índices en `rings`).
    polygons: Vec<(usize, Vec<usize>)>,
}

impl Topology {
    /// `pin_corners`: dejar fijos también los vértices donde los anillos
    /// solo se tocan (ver más abajo).
    fn build(features: &[&[Polygon]], pin_corners: bool) -> Topology {
        Topology::build_with(features, pin_corners, &[])
    }

    /// Como [`Topology::build`]; en los vértices `joints` (dameros unidos)
    /// se suelta también el anillo que pasa dos veces.
    fn build_with(features: &[&[Polygon]], pin_corners: bool, joints: &[(f64, f64)]) -> Topology {
        let mut index: HashMap<(i64, i64), usize> = HashMap::new();
        let mut pts: Vec<(f64, f64)> = Vec::new();
        let mut rings: Vec<RingTopo> = Vec::new();
        let mut seqs: Vec<Vec<usize>> = Vec::new();
        let mut polygons = Vec::new();
        for (fi, polys) in features.iter().enumerate() {
            for (pi, poly) in polys.iter().enumerate() {
                let mut ids = Vec::with_capacity(1 + poly.holes.len());
                for (hi, ring) in std::iter::once(&poly.outer).chain(&poly.holes).enumerate() {
                    let mut seq: Vec<usize> = Vec::with_capacity(ring.len());
                    for &p in ring {
                        let key = ((p.0 * QUANTUM).round() as i64, (p.1 * QUANTUM).round() as i64);
                        let id = *index.entry(key).or_insert_with(|| {
                            pts.push(p);
                            pts.len() - 1
                        });
                        if seq.last() != Some(&id) {
                            seq.push(id);
                        }
                    }
                    while seq.len() > 1 && seq.first() == seq.last() {
                        seq.pop();
                    }
                    let degenerate = seq.iter().collect::<HashSet<_>>().len() < 3;
                    ids.push(rings.len());
                    rings.push(RingTopo {
                        feature: fi,
                        polygon: pi,
                        hole: hi.checked_sub(1),
                        parts: Vec::new(),
                        degenerate,
                        sliver: false,
                        area_m2: geom::ring_area_m2(ring),
                    });
                    seqs.push(if degenerate { Vec::new() } else { seq });
                }
                polygons.push((ids[0], ids[1..].to_vec()));
            }
        }
        remove_slivers(&mut rings, &mut seqs);
        add_tee_vertices(&pts, &mut seqs);

        // Cuántos anillos usan cada lado, y los nodos: vértices con más (o
        // menos) de dos lados, o donde cambia cuántos anillos usan el lado.
        let undirected = |a: usize, b: usize| (a.min(b), a.max(b));
        let mut uses: HashMap<(usize, usize), u32> = HashMap::new();
        for seq in &seqs {
            for i in 0..seq.len() {
                *uses.entry(undirected(seq[i], seq[(i + 1) % seq.len()])).or_default() += 1;
            }
        }
        let mut degree = vec![0u32; pts.len()];
        for &(a, b) in uses.keys() {
            degree[a] += 1;
            degree[b] += 1;
        }
        let mut is_node: Vec<bool> = degree.iter().map(|&d| d != 2).collect();
        if !pin_corners {
            let twice: HashSet<usize> = joints
                .iter()
                .filter_map(|p| index.get(&((p.0 * QUANTUM).round() as i64, (p.1 * QUANTUM).round() as i64)).copied())
                .collect();
            release_corner_touches(&seqs, &degree, &mut is_node, &twice);
        }
        for seq in &seqs {
            let n = seq.len();
            for i in 0..n {
                let (prev, v, next) = (seq[(i + n - 1) % n], seq[i], seq[(i + 1) % n]);
                if uses[&undirected(prev, v)] != uses[&undirected(v, next)] {
                    is_node[v] = true;
                }
            }
        }

        // Cada anillo, partido en bordes. Un borde se identifica por su
        // primer lado (en el sentido canónico), que no comparte con otro.
        let mut edges: Vec<Edge> = Vec::new();
        let mut by_key: HashMap<(usize, usize), usize> = HashMap::new();
        for (ri, seq) in seqs.iter().enumerate() {
            let n = seq.len();
            if n == 0 {
                continue;
            }
            let mut parts = Vec::new();
            match (0..n).find(|&i| is_node[seq[i]]) {
                None => {
                    // Sin nodos: desde el vértice de menor índice, hacia su
                    // vecino menor (así lo arman igual los dos anillos).
                    let p = (0..n).min_by_key(|&i| seq[i]).unwrap_or(0);
                    let forward = seq[(p + 1) % n] <= seq[(p + n - 1) % n];
                    let verts: Vec<usize> = (0..n)
                        .map(|k| if forward { seq[(p + k) % n] } else { seq[(p + n - k) % n] })
                        .collect();
                    let key = (verts[0], verts[1]);
                    let id = *by_key.entry(key).or_insert_with(|| {
                        edges.push(Edge { verts, closed: true, users: Vec::new() });
                        edges.len() - 1
                    });
                    edges[id].users.push(ri);
                    parts.push((id, !forward));
                }
                Some(start) => {
                    let mut cur = vec![seq[start]];
                    for k in 1..=n {
                        let v = seq[(start + k) % n];
                        cur.push(v);
                        if !is_node[v] {
                            continue;
                        }
                        let fwd = (cur[0], cur[1]);
                        let rev = (cur[cur.len() - 1], cur[cur.len() - 2]);
                        let reversed = rev < fwd;
                        let key = if reversed { rev } else { fwd };
                        let id = match by_key.get(&key) {
                            Some(&id) => id,
                            None => {
                                let mut verts = std::mem::take(&mut cur);
                                if reversed {
                                    verts.reverse();
                                }
                                edges.push(Edge { verts, closed: false, users: Vec::new() });
                                by_key.insert(key, edges.len() - 1);
                                edges.len() - 1
                            }
                        };
                        edges[id].users.push(ri);
                        parts.push((id, reversed));
                        cur = vec![v];
                    }
                }
            }
            rings[ri].parts = parts;
        }
        Topology { pts, edges, rings, polygons }
    }

    /// Vértices del anillo (sin repetir el primero al final) con los bordes
    /// como están en `simp`.
    fn ring_ids(&self, ri: usize, simp: &[Vec<usize>]) -> Vec<usize> {
        let mut out: Vec<usize> = Vec::new();
        for &(e, reversed) in &self.rings[ri].parts {
            let verts = &simp[e];
            let mut push = |id: usize| {
                if out.last() != Some(&id) {
                    out.push(id);
                }
            };
            if reversed {
                verts.iter().rev().for_each(|&id| push(id));
            } else {
                verts.iter().for_each(|&id| push(id));
            }
        }
        while out.len() > 1 && out.first() == out.last() {
            out.pop();
        }
        out
    }

    /// Bordes simplificados que hay que simplificar menos: los que se
    /// cruzan con otro, deforman un anillo o dejan un hueco afuera. Para los
    /// que solo se cruzan, también dónde (el medio de cada lado que cruza).
    fn conflicts(&self, pts: &[(f64, f64)], simp: &[Vec<usize>], tol: &[f64]) -> (HashSet<usize>, Spots) {
        let movable = |e: usize| tol[e] > 0.0;
        let mut bad: HashSet<usize> = HashSet::new();
        let mut spots: Spots = HashMap::new();
        let mark_ring = |bad: &mut HashSet<usize>, ri: usize| {
            bad.extend(self.rings[ri].parts.iter().map(|&(e, _)| e).filter(|&e| movable(e)));
        };

        // Anillos degenerados o deformados.
        for (ri, r) in self.rings.iter().enumerate() {
            if r.degenerate || !r.parts.iter().any(|&(e, _)| movable(e)) {
                continue;
            }
            let ids = self.ring_ids(ri, simp);
            let distinct = ids.iter().collect::<HashSet<_>>().len();
            let area = geom::ring_area_m2(&coords(pts, &ids));
            if distinct < 3 || (r.area_m2 > 0.0 && (area - r.area_m2).abs() / r.area_m2 > MAX_RING_AREA_CHANGE) {
                self.rings[ri].parts.iter().for_each(|&(e, _)| why(e, || format!("anillo {ri} (zona {}): área {:.0} → {area:.0} m², {distinct} vértices", r.feature, r.area_m2)));
                mark_ring(&mut bad, ri);
            }
        }

        // Huecos que quedarían afuera de su polígono.
        for (outer, holes) in &self.polygons {
            if holes.is_empty() || self.rings[*outer].degenerate {
                continue;
            }
            let touched = std::iter::once(outer).chain(holes).any(|&ri| self.rings[ri].parts.iter().any(|&(e, _)| movable(e)));
            if !touched {
                continue;
            }
            let outer_ids = self.ring_ids(*outer, simp);
            let on_outer: HashSet<usize> = outer_ids.iter().copied().collect();
            let outer_ring = coords(pts, &outer_ids);
            for &h in holes {
                if self.rings[h].degenerate {
                    continue;
                }
                let hole_ids = self.ring_ids(h, simp);
                if let Some(&v) = hole_ids.iter().find(|v| !on_outer.contains(v)) {
                    if !geom::point_in_ring(pts[v], &outer_ring) {
                        self.rings[*outer].parts.iter().for_each(|&(e, _)| why(e, || format!("hueco {h} afuera del anillo {outer} (zona {})", self.rings[*outer].feature)));
                        mark_ring(&mut bad, *outer);
                        mark_ring(&mut bad, h);
                    }
                }
            }
        }

        // Lados que se cruzan o se superponen (con una grilla para no
        // comparar todos contra todos).
        let mut segs: Vec<(usize, usize, usize)> = Vec::new();
        for (e, verts) in simp.iter().enumerate() {
            let m = verts.len();
            let count = if self.edges[e].closed { m } else { m.saturating_sub(1) };
            for i in 0..count {
                segs.push((e, verts[i], verts[(i + 1) % m]));
            }
        }
        if segs.is_empty() {
            return (bad, spots);
        }
        // Los marcados hasta acá se rehacen enteros (no hay un lugar).
        let whole = bad.clone();
        let (mut minx, mut miny, mut maxx, mut maxy) = (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for &(x, y) in pts {
            minx = minx.min(x);
            miny = miny.min(y);
            maxx = maxx.max(x);
            maxy = maxy.max(y);
        }
        let (w, h) = ((maxx - minx).max(1e-12), (maxy - miny).max(1e-12));
        let cell = (w * h / segs.len() as f64).sqrt() * 2.0;
        let cols = ((w / cell).ceil() as usize).clamp(1, 4096);
        let rows = ((h / cell).ceil() as usize).clamp(1, 4096);
        let cell_of = |x: f64, y: f64| {
            let cx = (((x - minx) / w * cols as f64) as usize).min(cols - 1);
            let cy = (((y - miny) / h * rows as f64) as usize).min(rows - 1);
            (cx, cy)
        };
        let mut grid: Vec<Vec<u32>> = vec![Vec::new(); cols * rows];
        for (si, &(_, a, b)) in segs.iter().enumerate() {
            let (pa, pb) = (pts[a], pts[b]);
            let (x0, y0) = cell_of(pa.0.min(pb.0), pa.1.min(pb.1));
            let (x1, y1) = cell_of(pa.0.max(pb.0), pa.1.max(pb.1));
            for cy in y0..=y1 {
                for cx in x0..=x1 {
                    grid[cy * cols + cx].push(si as u32);
                }
            }
        }
        for cell in &grid {
            for (k, &i) in cell.iter().enumerate() {
                let (ei, a, b) = segs[i as usize];
                for &j in &cell[k + 1..] {
                    let (ej, c, d) = segs[j as usize];
                    if !(movable(ei) || movable(ej)) || (whole.contains(&ei) && whole.contains(&ej)) {
                        continue;
                    }
                    if segments_conflict(pts, (a, b), (c, d)) {
                        why(ei, || format!("cruza el borde {ej} ({} usos, mov. {})", self.edges[ej].users.len(), movable(ej)));
                        why(ej, || format!("cruza el borde {ei} ({} usos, mov. {})", self.edges[ei].users.len(), movable(ei)));
                        let mid = |p: usize, q: usize| ((pts[p].0 + pts[q].0) / 2.0, (pts[p].1 + pts[q].1) / 2.0);
                        for (e, spot) in [(ei, mid(a, b)), (ej, mid(c, d))] {
                            if movable(e) {
                                bad.insert(e);
                                spots.entry(e).or_default().push(spot);
                            }
                        }
                    }
                }
            }
        }
        spots.retain(|e, _| !whole.contains(e));
        (bad, spots)
    }

    fn assemble(&self, pts: &[(f64, f64)], simp: &[Vec<usize>], features: &[&[Polygon]]) -> Vec<Vec<Polygon>> {
        let mut out: Vec<Vec<Polygon>> = features.iter().map(|f| f.to_vec()).collect();
        for (ri, r) in self.rings.iter().enumerate() {
            if r.degenerate {
                continue;
            }
            let ring: Ring = geom::closed(&coords(pts, &self.ring_ids(ri, simp)));
            let poly = &mut out[r.feature][r.polygon];
            match r.hole {
                None => poly.outer = ring,
                Some(h) => poly.holes[h] = ring,
            }
        }
        // Sin los restos de área despreciable (huecos, o polígonos enteros
        // si el externo lo es), salvo que la zona se quede sin nada.
        for (fi, polys) in out.iter_mut().enumerate() {
            let rings_of = |pi: usize| self.rings.iter().filter(move |r| r.feature == fi && r.polygon == pi);
            let keep: Vec<bool> = (0..polys.len()).map(|pi| !rings_of(pi).any(|r| r.hole.is_none() && r.sliver)).collect();
            for (pi, poly) in polys.iter_mut().enumerate() {
                let mut holes: Vec<usize> = rings_of(pi).filter(|r| r.sliver).filter_map(|r| r.hole).collect();
                holes.sort_unstable_by(|a, b| b.cmp(a));
                holes.into_iter().for_each(|h| {
                    poly.holes.remove(h);
                });
            }
            if keep.iter().any(|&k| k) {
                let mut k = keep.iter();
                polys.retain(|_| *k.next().expect("uno por polígono"));
            }
        }
        out
    }

    /// Corta un borde por sus vértices originales alrededor de los lugares
    /// (`spots`) donde la curva nueva se cruza con algo, dejando `margin_m`
    /// metros de cada lado. Así solo esos tramos se suavizan menos, y no el
    /// borde entero. Sirve para el contorno de un lote que roza el de otro
    /// dibujado aparte (sin compartir vértices): si no, ese roce dejaría
    /// todo el contorno como estaba. Devuelve los tramos (el primero sigue
    /// siendo `e`) y si cada uno tiene un cruce; nada si no hay dónde cortar.
    fn split_around(&mut self, e: usize, spots: &[(f64, f64)], margin_m: f64) -> Option<Vec<(usize, bool)>> {
        let edge = &self.edges[e];
        let (verts, closed) = (&edge.verts, edge.closed);
        let n = verts.len();
        if n < 3 {
            return None;
        }
        let origin = self.pts[verts[0]];
        let local: Vec<(f64, f64)> = verts.iter().map(|&v| geom::to_local(origin, self.pts[v])).collect();
        let segs = if closed { n } else { n - 1 };
        // Largo hasta cada vértice (en un anillo, `cum[n]` es el total).
        let mut cum = vec![0.0; segs + 1];
        for i in 0..segs {
            let (a, b) = (local[i], local[(i + 1) % n]);
            cum[i + 1] = cum[i] + (b.0 - a.0).hypot(b.1 - a.1);
        }
        let total = cum[segs];
        // Para cada lugar: el lado de la línea original más cercano.
        let on_seg: Vec<usize> = spots
            .iter()
            .map(|&s| {
                let p = geom::to_local(origin, s);
                let dist = |i: usize| {
                    let (a, b) = (local[i], local[(i + 1) % n]);
                    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
                    let len2 = dx * dx + dy * dy;
                    let t = if len2 > 0.0 { (((p.0 - a.0) * dx + (p.1 - a.1) * dy) / len2).clamp(0.0, 1.0) } else { 0.0 };
                    (a.0 + dx * t - p.0).hypot(a.1 + dy * t - p.1)
                };
                (0..segs).min_by(|&i, &j| dist(i).total_cmp(&dist(j))).unwrap_or(0)
            })
            .collect();
        let mut cuts: Vec<usize> = Vec::new();
        for &i in &on_seg {
            let (from, to) = (cum[i] - margin_m, cum[i + 1] + margin_m);
            if closed {
                if to - from >= total {
                    continue;
                }
                let from = from.rem_euclid(total);
                let to = to.rem_euclid(total);
                let lo = (0..n).rev().find(|&k| cum[k] <= from).unwrap_or(0);
                let hi = (0..n).find(|&k| cum[k] >= to).unwrap_or(0);
                if lo != hi {
                    cuts.extend([lo, hi]);
                }
            } else {
                if let Some(lo) = (1..n - 1).rev().find(|&k| cum[k] <= from) {
                    cuts.push(lo);
                }
                if let Some(hi) = (1..n - 1).find(|&k| cum[k] >= to) {
                    cuts.push(hi);
                }
            }
        }
        cuts.sort_unstable();
        cuts.dedup();
        if cuts.is_empty() || (closed && cuts.len() < 2) {
            return None;
        }
        // Límites de los tramos (en un anillo, desde el primer corte y
        // dando la vuelta).
        let bounds: Vec<usize> = if closed {
            cuts.iter().copied().chain(std::iter::once(cuts[0] + n)).collect()
        } else {
            std::iter::once(0).chain(cuts.iter().copied()).chain(std::iter::once(n - 1)).collect()
        };
        let (users, verts) = (edge.users.clone(), verts.clone());
        let mut pieces: Vec<(usize, bool)> = Vec::with_capacity(bounds.len() - 1);
        for k in 0..bounds.len() - 1 {
            let (b0, b1) = (bounds[k], bounds[k + 1]);
            let piece: Vec<usize> = (b0..=b1).map(|i| verts[i % n]).collect();
            let crossed = on_seg.iter().any(|&i| {
                let i = if closed && i < bounds[0] { i + n } else { i };
                b0 <= i && i < b1
            });
            let id = if k == 0 { e } else { self.edges.len() };
            let new = Edge { verts: piece, closed: false, users: users.clone() };
            if k == 0 {
                self.edges[e] = new;
            } else {
                self.edges.push(new);
            }
            pieces.push((id, crossed));
        }
        // Los anillos que lo recorren pasan por los tramos, en orden.
        let ids: Vec<usize> = pieces.iter().map(|&(id, _)| id).collect();
        let mut rings: Vec<usize> = users;
        rings.dedup();
        for ri in rings {
            let parts = std::mem::take(&mut self.rings[ri].parts);
            self.rings[ri].parts = parts
                .into_iter()
                .flat_map(|(pe, rev)| {
                    if pe != e {
                        vec![(pe, rev)]
                    } else if rev {
                        ids.iter().rev().map(|&id| (id, true)).collect()
                    } else {
                        ids.iter().map(|&id| (id, false)).collect()
                    }
                })
                .collect();
        }
        Some(pieces)
    }
}

/// Suelta los vértices donde los anillos solo se tocan: dos píxeles unidos
/// por una esquina, o un hueco que toca el borde de su polígono. Ahí no se
/// junta nada que haya que mantener: si quedaran fijos, cada parte se
/// redondearía colgada de ese punto (un "chupetín"). Sueltos, cada borde
/// pasa de largo y las partes se separan un poco al suavizar.
///
/// Un vértice se suelta si cada anillo pasa por él una sola vez y todos los
/// que usan un mismo lado lo siguen por el mismo lado de salida: así los
/// bordes quedan bien definidos sin cortarlos ahí. Donde se juntan zonas
/// distintas (una T, cuatro zonas en cruz) los anillos doblan para lados
/// distintos y el vértice queda fijo. En `twice` (dameros unidos) un anillo
/// puede pasar dos veces: el que une las dos partes.
fn release_corner_touches(seqs: &[Vec<usize>], degree: &[u32], is_node: &mut [bool], twice: &HashSet<usize>) {
    let undirected = |a: usize, b: usize| (a.min(b), a.max(b));
    let mut partner: HashMap<(usize, (usize, usize)), (usize, usize)> = HashMap::new();
    let mut keep = vec![false; is_node.len()];
    for seq in seqs {
        let n = seq.len();
        let mut seen: HashSet<usize> = HashSet::new();
        for i in 0..n {
            let (prev, v, next) = (seq[(i + n - 1) % n], seq[i], seq[(i + 1) % n]);
            if !is_node[v] || keep[v] {
                continue;
            }
            let (a, b) = (undirected(prev, v), undirected(v, next));
            if (!seen.insert(v) && !twice.contains(&v)) || a == b {
                keep[v] = true;
                continue;
            }
            for (s, t) in [(a, b), (b, a)] {
                if *partner.entry((v, s)).or_insert(t) != t {
                    keep[v] = true;
                }
            }
        }
    }
    for v in 0..is_node.len() {
        if is_node[v] && !keep[v] && degree[v] >= 4 && degree[v].is_multiple_of(2) {
            is_node[v] = false;
        }
    }
}

/// Motivos de los conflictos (solo en el diagnóstico de pruebas).
#[cfg(test)]
static WHY: std::sync::Mutex<Option<Vec<(usize, String)>>> = std::sync::Mutex::new(None);

#[cfg(test)]
fn why(e: usize, reason: impl FnOnce() -> String) {
    if let Some(log) = WHY.lock().unwrap().as_mut() {
        log.push((e, reason()));
    }
}

#[cfg(not(test))]
fn why(_: usize, _: impl FnOnce() -> String) {}

/// Un anillo de menos de esto (10 cm × 10 cm) no es una zona: es un resto
/// de la poligonización (un "puntito" de área casi cero).
const SLIVER_M2: f64 = 0.01;

/// Saca los anillos de área despreciable: sus vértices se juntan en uno en
/// todas las zonas que los usan (la vecina pierde el entrante de un par de
/// cm que lo rodeaba) y el anillo queda marcado para no escribirlo.
fn remove_slivers(rings: &mut [RingTopo], seqs: &mut [Vec<usize>]) {
    let mut remap: HashMap<usize, usize> = HashMap::new();
    for (r, seq) in rings.iter_mut().zip(seqs.iter_mut()) {
        if !r.degenerate && r.area_m2 < SLIVER_M2 {
            let rep = seq[0];
            for &v in seq.iter() {
                remap.entry(v).or_insert(rep);
            }
            r.degenerate = true;
            r.sliver = true;
            seq.clear();
        }
    }
    if remap.is_empty() {
        return;
    }
    for (r, seq) in rings.iter_mut().zip(seqs.iter_mut()) {
        if seq.is_empty() || !seq.iter().any(|v| remap.contains_key(v)) {
            continue;
        }
        let mut out: Vec<usize> = seq.iter().map(|v| *remap.get(v).unwrap_or(v)).collect();
        // Vértices repetidos seguidos, y picos de ida y vuelta (a b a → a).
        loop {
            out.dedup();
            while out.len() > 1 && out.first() == out.last() {
                out.pop();
            }
            let n = out.len();
            let Some(i) = (0..n).find(|&i| n >= 3 && out[(i + n - 1) % n] == out[(i + 1) % n]) else { break };
            let next = (i + 1) % n;
            let (hi, lo) = (i.max(next), i.min(next));
            out.remove(hi);
            out.remove(lo);
        }
        if out.iter().collect::<HashSet<_>>().len() < 3 {
            r.degenerate = true;
            r.sliver = true;
            out.clear();
        }
        *seq = out;
    }
}

/// Un vértice a menos de esto de un lado se toma como que está sobre él
/// (hay archivos con las coordenadas redondeadas a 1 cm).
const TEE_TOL_M: f64 = 0.05;

/// Uniones en T: un vértice de una zona que cae en medio de un lado de otra
/// (la vecina no tiene ese vértice, por ejemplo porque sacó los vértices
/// alineados). Sin arreglarlo, ese tramo de borde parece de una sola zona
/// (no se toca) y el borde que sale de la T siempre "cruza" el lado largo
/// (no se puede rehacer). Se agrega el vértice al lado, para que las dos
/// zonas recorran el borde con los mismos vértices.
fn add_tee_vertices(pts: &[(f64, f64)], seqs: &mut [Vec<usize>]) {
    let used: Vec<usize> = {
        let mut seen = vec![false; pts.len()];
        seqs.iter().flatten().for_each(|&v| seen[v] = true);
        (0..pts.len()).filter(|&v| seen[v]).collect()
    };
    let segs: Vec<(usize, usize)> =
        (0..seqs.len()).flat_map(|r| (0..seqs[r].len()).map(move |i| (r, i))).collect();
    if segs.is_empty() {
        return;
    }
    let ends = |&(r, i): &(usize, usize)| {
        let s = &seqs[r];
        (s[i], s[(i + 1) % s.len()])
    };
    let (mut minx, mut miny, mut maxx, mut maxy) = (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for &v in &used {
        let (x, y) = pts[v];
        minx = minx.min(x);
        miny = miny.min(y);
        maxx = maxx.max(x);
        maxy = maxy.max(y);
    }
    let (w, h) = ((maxx - minx).max(1e-12), (maxy - miny).max(1e-12));
    let cell = (w * h / segs.len() as f64).sqrt() * 2.0;
    let cols = ((w / cell).ceil() as usize).clamp(1, 4096);
    let rows = ((h / cell).ceil() as usize).clamp(1, 4096);
    let cell_of = |x: f64, y: f64| {
        let cx = (((x - minx) / w * cols as f64).max(0.0) as usize).min(cols - 1);
        let cy = (((y - miny) / h * rows as f64).max(0.0) as usize).min(rows - 1);
        (cx, cy)
    };
    // El margen cubre la tolerancia (≈ 1e-7° por 5 mm) en los bordes de celda.
    let pad = 1e-7;
    let mut grid: Vec<Vec<u32>> = vec![Vec::new(); cols * rows];
    for (si, s) in segs.iter().enumerate() {
        let (a, b) = ends(s);
        let (pa, pb) = (pts[a], pts[b]);
        let (x0, y0) = cell_of(pa.0.min(pb.0) - pad, pa.1.min(pb.1) - pad);
        let (x1, y1) = cell_of(pa.0.max(pb.0) + pad, pa.1.max(pb.1) + pad);
        for cy in y0..=y1 {
            for cx in x0..=x1 {
                grid[cy * cols + cx].push(si as u32);
            }
        }
    }
    // Por lado: (posición a lo largo, vértice) de los que caen encima.
    let mut inserts: HashMap<(usize, usize), Vec<(f64, usize)>> = HashMap::new();
    for &v in &used {
        let p = pts[v];
        let (cx, cy) = cell_of(p.0, p.1);
        for &si in &grid[cy * cols + cx] {
            let s = segs[si as usize];
            let (a, b) = ends(&s);
            if a == v || b == v {
                continue;
            }
            let (lp, lb) = (geom::to_local(pts[a], p), geom::to_local(pts[a], pts[b]));
            let len2 = lb.0 * lb.0 + lb.1 * lb.1;
            if len2 == 0.0 {
                continue;
            }
            let t = (lp.0 * lb.0 + lp.1 * lb.1) / len2;
            let len = len2.sqrt();
            let dist = (lp.0 * lb.1 - lp.1 * lb.0).abs() / len;
            // Si el anillo ya pasa por `v`, es un estrechamiento del mismo
            // anillo (con coordenadas redondeadas puede quedar a mm de otro
            // lado suyo): insertarlo lo haría tocarse a sí mismo.
            if dist <= TEE_TOL_M && t * len > TEE_TOL_M && (1.0 - t) * len > TEE_TOL_M && !seqs[s.0].contains(&v) {
                inserts.entry(s).or_default().push((t, v));
            }
        }
    }
    if inserts.is_empty() {
        return;
    }
    for (r, seq) in seqs.iter_mut().enumerate() {
        if !(0..seq.len()).any(|i| inserts.contains_key(&(r, i))) {
            continue;
        }
        let mut out = Vec::with_capacity(seq.len() + 8);
        for (i, &v) in seq.iter().enumerate() {
            out.push(v);
            if let Some(list) = inserts.get_mut(&(r, i)) {
                list.sort_by(|x, y| x.0.total_cmp(&y.0));
                list.dedup_by_key(|x| x.1);
                out.extend(list.iter().map(|&(_, v)| v));
            }
        }
        *seq = out;
    }
}

/// ¿Los lados `s` y `t` (índices de vértices) se cruzan o se superponen?
/// Compartir un extremo es normal (lados seguidos, o bordes que salen del
/// mismo nodo), salvo que uno vuelva sobre el otro.
fn segments_conflict(pts: &[(f64, f64)], (a, b): (usize, usize), (c, d): (usize, usize)) -> bool {
    let shared = [a == c, a == d, b == c, b == d].iter().filter(|&&x| x).count();
    match shared {
        0 => geom::segments_intersect(pts[a], pts[b], pts[c], pts[d]),
        1 => {
            let (p, q1, q2) = if a == c {
                (a, b, d)
            } else if a == d {
                (a, b, c)
            } else if b == c {
                (b, a, d)
            } else {
                (b, a, c)
            };
            let (p, q1, q2) = (pts[p], pts[q1], pts[q2]);
            let (u, v) = ((q1.0 - p.0, q1.1 - p.1), (q2.0 - p.0, q2.1 - p.1));
            let cross = u.0 * v.1 - u.1 * v.0;
            let dot = u.0 * v.0 + u.1 * v.1;
            let scale = (u.0.hypot(u.1)) * (v.0.hypot(v.1));
            dot > 0.0 && cross.abs() <= 1e-12 * scale
        }
        // El mismo lado dos veces, o un lado de largo cero.
        _ => true,
    }
}

fn coords(pts: &[(f64, f64)], ids: &[usize]) -> Vec<(f64, f64)> {
    ids.iter().map(|&i| pts[i]).collect()
}

/// Douglas-Peucker sobre una línea (o un anillo, sin repetir el primer
/// vértice al final): qué vértices quedan.
fn dp_keep(line: &[(f64, f64)], closed: bool, tol: f64) -> Vec<bool> {
    let n = line.len();
    let mut keep = vec![true; n];
    if tol <= 0.0 || n <= 2 || (closed && n <= 3) {
        return keep;
    }
    keep.iter_mut().for_each(|k| *k = false);
    keep[0] = true;
    if closed {
        // Anillo: se fija también el vértice más lejano al primero (DP
        // necesita dos extremos fijos).
        let mut ring = line.to_vec();
        ring.push(line[0]);
        let d = |p: (f64, f64)| (p.0 - line[0].0).hypot(p.1 - line[0].1);
        let far = (1..n).max_by(|&i, &j| d(line[i]).total_cmp(&d(line[j]))).unwrap_or(1);
        keep.push(true);
        keep[far] = true;
        geom::dp(&ring, tol, &mut keep, 0, far);
        geom::dp(&ring, tol, &mut keep, far, n);
        keep.pop();
    } else {
        keep[n - 1] = true;
        geom::dp(line, tol, &mut keep, 0, n - 1);
    }
    keep
}

fn dp_line(line: &[(f64, f64)], closed: bool, tol: f64) -> Vec<(f64, f64)> {
    line.iter().zip(dp_keep(line, closed, tol)).filter(|(_, k)| *k).map(|(&p, _)| p).collect()
}

fn simplify_edge(pts: &[(f64, f64)], edge: &Edge, tol: f64) -> Vec<usize> {
    let origin = pts[edge.verts[0]];
    let local: Vec<(f64, f64)> = edge.verts.iter().map(|&v| geom::to_local(origin, pts[v])).collect();
    edge.verts.iter().zip(dp_keep(&local, edge.closed, tol)).filter(|(_, k)| *k).map(|(&v, _)| v).collect()
}

// ---------------------------------------------------------------------
// Suavizado
// ---------------------------------------------------------------------
//
// Smoothify simplifica a la escala y después corta esquinas (Chaikin). En
// una escalera de píxeles eso corre el borde: Douglas-Peucker se queda con
// las esquinas de un lado y Chaikin achica cada curva hacia adentro. Acá se
// usa Taubin, que borra las ondas cortas (los escalones) y deja las largas
// (la forma de la zona) en su lugar: el borde pasa por el medio de los
// escalones y cambia de dosis mucho menos superficie.

/// Puntos cada esto × la escala antes de suavizar.
const RESAMPLE_FACTOR: f64 = 0.5;
/// Nunca más juntos que esto (para que un borde largo no pese de más).
const MIN_RESAMPLE_M: f64 = 0.1;
/// Pasadas de Taubin: con estas, una onda de menos de ~3 veces la escala
/// se borra y una de más de ~6 veces queda como estaba.
const TAUBIN_PAIRS: usize = 20;
const TAUBIN_LAMBDA: f64 = 0.5;
const TAUBIN_MU: f64 = -0.53;
/// Al final se sacan los vértices que se apartan menos que esto × la
/// escala de la curva: no se nota y el archivo pesa mucho menos.
const FINAL_SIMPLIFY_FACTOR: f64 = 0.1;
/// ... pero nunca menos que esto: a escala chica, los puntos del remuestreo
/// dejarían más vértices que el original.
const FINAL_SIMPLIFY_MIN_M: f64 = 0.25;
/// Sin reducir vértices, la spline se arma con esto × los vértices del
/// borde antes de repartirlos, para que sigan la curva y no sus cuerdas.
const DENSIFY_OVERSAMPLE: usize = 4;

/// Largo de la línea (en una cerrada, con el tramo que vuelve al inicio).
fn length(line: &[(f64, f64)], closed: bool) -> f64 {
    let back = if closed { line.last().copied().zip(line.first().copied()) } else { None };
    line.windows(2).map(|w| (w[0], w[1])).chain(back).map(|(a, b)| (b.0 - a.0).hypot(b.1 - a.1)).sum()
}

/// Puntos cada `h` metros a lo largo de la línea (en una abierta, los
/// extremos quedan).
fn resample(line: &[(f64, f64)], closed: bool, h: f64) -> Vec<(f64, f64)> {
    let count = ((length(line, closed) / h).round() as usize).max(if closed { 8 } else { 2 });
    resample_n(line, closed, count)
}

/// La línea partida en `count` tramos iguales: `count` puntos en una
/// cerrada, `count + 1` (con los dos extremos) en una abierta.
fn resample_n(line: &[(f64, f64)], closed: bool, count: usize) -> Vec<(f64, f64)> {
    let mut pts = line.to_vec();
    if closed {
        pts.push(line[0]);
    }
    let step = length(line, closed) / count as f64;
    let mut out = Vec::with_capacity(count + 1);
    let (mut seg, mut seg_start) = (0usize, 0.0f64);
    for k in 0..count {
        let s = k as f64 * step;
        loop {
            let len = (pts[seg + 1].0 - pts[seg].0).hypot(pts[seg + 1].1 - pts[seg].1);
            if s <= seg_start + len || seg + 2 >= pts.len() {
                let t = if len > 0.0 { ((s - seg_start) / len).clamp(0.0, 1.0) } else { 0.0 };
                let (a, b) = (pts[seg], pts[seg + 1]);
                out.push((a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t));
                break;
            }
            seg_start += len;
            seg += 1;
        }
    }
    if !closed {
        out.extend(line.last());
    }
    out
}

/// Suavizado de Taubin (pasadas λ y μ alternadas): saca las ondas cortas
/// sin achicar las curvas como un promedio común. En una línea abierta los
/// extremos no se mueven.
fn taubin(line: &[(f64, f64)], closed: bool, pairs: usize) -> Vec<(f64, f64)> {
    let mut cur = line.to_vec();
    let n = cur.len();
    if n < 3 {
        return cur;
    }
    let mut next = cur.clone();
    for _ in 0..pairs {
        for f in [TAUBIN_LAMBDA, TAUBIN_MU] {
            for i in 0..n {
                if !closed && (i == 0 || i == n - 1) {
                    continue;
                }
                let (a, b, p) = (cur[(i + n - 1) % n], cur[(i + 1) % n], cur[i]);
                next[i] = (p.0 + f * ((a.0 + b.0) / 2.0 - p.0), p.1 + f * ((a.1 + b.1) / 2.0 - p.1));
            }
            std::mem::swap(&mut cur, &mut next);
        }
    }
    cur
}

/// Spline de Catmull-Rom por los puntos de la línea, con `k` puntos por
/// tramo: pasa por todos ellos y redondea entre uno y otro.
fn catmull_rom(line: &[(f64, f64)], closed: bool, k: usize) -> Vec<(f64, f64)> {
    let n = line.len() as isize;
    let at = |i: isize| -> (f64, f64) {
        if closed {
            line[i.rem_euclid(n) as usize]
        } else if i < 0 {
            let (a, b) = (line[0], line[1]);
            (2.0 * a.0 - b.0, 2.0 * a.1 - b.1)
        } else if i >= n {
            let (a, b) = (line[n as usize - 1], line[n as usize - 2]);
            (2.0 * a.0 - b.0, 2.0 * a.1 - b.1)
        } else {
            line[i as usize]
        }
    };
    let spans = if closed { n } else { n - 1 };
    let mut out = Vec::with_capacity(spans as usize * k + 1);
    for s in 0..spans {
        let (p0, p1, p2, p3) = (at(s - 1), at(s), at(s + 1), at(s + 2));
        for j in 0..k {
            let t = j as f64 / k as f64;
            let (t2, t3) = (t * t, t * t * t);
            let c = |a: f64, b: f64, c: f64, d: f64| {
                0.5 * (2.0 * b + (c - a) * t + (2.0 * a - 5.0 * b + 4.0 * c - d) * t2 + (3.0 * b - a - 3.0 * c + d) * t3)
            };
            out.push((c(p0.0, p1.0, p2.0, p3.0), c(p0.1, p1.1, p2.1, p3.1)));
        }
    }
    if !closed {
        out.extend(line.last());
    }
    out
}

/// La curva suave de un borde a la escala `scale_m`. Los extremos (nodos
/// donde se juntan tres zonas o el contorno) no se mueven; los vértices
/// nuevos se agregan a `pts`. Con `reduce`, se sacan los vértices que no
/// cambian la forma; sin él, el borde queda con al menos tantos vértices
/// como tenía, repartidos a lo largo de la curva.
fn smooth_edge(pts: &mut Vec<(f64, f64)>, edge: &Edge, scale_m: f64, reduce: bool) -> Vec<usize> {
    let n = edge.verts.len();
    if scale_m <= 0.0 || n <= 2 || (edge.closed && n <= 3) {
        return edge.verts.clone();
    }
    let closed = edge.closed;
    let origin = pts[edge.verts[0]];
    let local: Vec<(f64, f64)> = edge.verts.iter().map(|&v| geom::to_local(origin, pts[v])).collect();
    let line = resample(&local, closed, (scale_m * RESAMPLE_FACTOR).max(MIN_RESAMPLE_M));
    let line = taubin(&line, closed, TAUBIN_PAIRS);
    let line = if reduce {
        dp_line(&line, closed, (scale_m * FINAL_SIMPLIFY_FACTOR).max(FINAL_SIMPLIFY_MIN_M))
    } else if line.len() < n {
        // Quedaron menos puntos que en el original: una spline por la curva,
        // partida en tantos tramos iguales como tenía el borde.
        let k = (DENSIFY_OVERSAMPLE * n).div_ceil(line.len()).max(2);
        resample_n(&catmull_rom(&line, closed, k), closed, if closed { n } else { n - 1 })
    } else {
        line
    };

    let last = line.len() - 1;
    line.iter()
        .enumerate()
        .map(|(i, &p)| {
            if !closed && i == 0 {
                edge.verts[0]
            } else if !closed && i == last {
                edge.verts[n - 1]
            } else {
                pts.push(geom::from_local(origin, p));
                pts.len() - 1
            }
        })
        .collect()
}

// ---------------------------------------------------------------------
// Superficie que cambia de dosis
// ---------------------------------------------------------------------

fn shoelace(r: &[(f64, f64)]) -> f64 {
    let n = r.len();
    (0..n).map(|i| r[i].0 * r[(i + 1) % n].1 - r[(i + 1) % n].0 * r[i].1).sum::<f64>() / 2.0
}

/// Dónde se cruzan los lados `ab` y `cd`: (t sobre `ab`, u sobre `cd`).
/// Si son paralelos, nada (si se superponen, entre ellos no hay área).
fn crossing(a: (f64, f64), b: (f64, f64), c: (f64, f64), d: (f64, f64)) -> Option<(f64, f64)> {
    const EPS: f64 = 1e-9;
    let (r, s) = ((b.0 - a.0, b.1 - a.1), (d.0 - c.0, d.1 - c.1));
    let den = r.0 * s.1 - r.1 * s.0;
    if den.abs() < 1e-12 {
        return None;
    }
    let (qx, qy) = (c.0 - a.0, c.1 - a.1);
    let t = (qx * s.1 - qy * s.0) / den;
    let u = (qx * r.1 - qy * r.0) / den;
    let inside = |v: f64| (-EPS..=1.0 + EPS).contains(&v);
    (inside(t) && inside(u)).then_some((t.clamp(0.0, 1.0), u.clamp(0.0, 1.0)))
}

/// Los puntos de `line` entre los parámetros `p` y `q` (el vértice `i` está
/// en `i`; en un anillo `q` puede pasar de largo y dar la vuelta), con `pp`
/// y `pq` en las puntas.
fn piece(line: &[(f64, f64)], p: f64, q: f64, pp: (f64, f64), pq: (f64, f64)) -> Vec<(f64, f64)> {
    let n = line.len();
    let mut out = vec![pp];
    let first = p.floor() as usize + 1;
    let last = q.ceil() as usize;
    for v in first..last {
        out.push(line[v % n]);
    }
    out.push(pq);
    out
}

/// m² entre la línea original de un borde y la nueva (mismos extremos, o
/// dos anillos): lo que pasa de una de las dos zonas a la otra. Cada lazo
/// entre dos cruces cuenta por su lado; no es lo que se gana menos lo que
/// se pierde.
fn swapped_m2(orig: &[(f64, f64)], new: &[(f64, f64)], closed: bool) -> f64 {
    let (no, nn) = (orig.len(), new.len());
    let so = if closed { no } else { no - 1 };
    let sn = if closed { nn } else { nn - 1 };
    let net = || {
        if closed {
            (shoelace(orig) - shoelace(new)).abs()
        } else {
            let mut ring = orig.to_vec();
            ring.extend(new[1..nn - 1].iter().rev());
            shoelace(&ring).abs()
        }
    };
    let bbox = |a: (f64, f64), b: (f64, f64)| (a.0.min(b.0), a.1.min(b.1), a.0.max(b.0), a.1.max(b.1));
    let new_boxes: Vec<_> = (0..sn).map(|j| bbox(new[j], new[(j + 1) % nn])).collect();
    // Cruces: (parámetro en la original, en la nueva, punto).
    let mut hits: Vec<(f64, f64, (f64, f64))> = Vec::new();
    for i in 0..so {
        let (a, b) = (orig[i], orig[(i + 1) % no]);
        let (x0, y0, x1, y1) = bbox(a, b);
        for (j, &(u0, v0, u1, v1)) in new_boxes.iter().enumerate() {
            if u0 > x1 || u1 < x0 || v0 > y1 || v1 < y0 {
                continue;
            }
            if let Some((t, u)) = crossing(a, b, new[j], new[(j + 1) % nn]) {
                hits.push((i as f64 + t, j as f64 + u, (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t)));
            }
        }
    }
    hits.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.total_cmp(&y.1)));
    // Un cruce en un vértice aparece en los dos lados que lo comparten.
    hits.dedup_by(|x, y| (x.2 .0 - y.2 .0).hypot(x.2 .1 - y.2 .1) < 1e-6);
    if !closed {
        hits.retain(|h| h.0 > 1e-9 && h.0 < so as f64 - 1e-9);
        hits.insert(0, (0.0, 0.0, orig[0]));
        hits.push((so as f64, sn as f64, orig[no - 1]));
    } else if hits.is_empty() {
        // Un anillo adentro del otro.
        return net();
    }
    // Los cruces tienen que aparecer en el mismo orden en las dos líneas
    // (en un anillo, salvo la vuelta). Si no, alcanza con la cota de abajo.
    let descents = hits.windows(2).filter(|w| w[1].1 < w[0].1).count();
    if descents > usize::from(closed) {
        return net();
    }
    let pieces = if closed { hits.len() } else { hits.len() - 1 };
    let mut total = 0.0;
    for k in 0..pieces {
        let (p0, n0, x0) = hits[k];
        let (mut p1, mut n1, x1) = hits[(k + 1) % hits.len()];
        if closed && p1 <= p0 {
            p1 += so as f64;
        }
        if closed && n1 < n0 {
            n1 += sn as f64;
        }
        let mut ring = piece(orig, p0, p1, x0, x1);
        let back = piece(new, n0, n1, x0, x1);
        ring.extend(back.iter().rev().skip(1).take(back.len().saturating_sub(2)));
        total += shoelace(&ring).abs();
    }
    total
}

// ---------------------------------------------------------------------
// Entrada
// ---------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Reshape {
    /// Douglas-Peucker: menos vértices, bordes rectos.
    Simplify,
    /// Taubin: bordes curvos, sin los escalones de los píxeles, con los
    /// vértices justos para la curva.
    Smooth,
    /// Como `Smooth`, pero cada borde queda con al menos tantos vértices
    /// como tenía.
    SmoothDense,
}

pub struct Reshaped {
    /// Polígonos de cada zona, en el mismo orden que la entrada.
    pub polygons: Vec<Vec<Polygon>>,
    /// Superficie que pasa de una zona a otra (cambia de dosis), en m².
    pub swapped_m2: f64,
}

/// Las zonas (polígonos de cada elemento, en el mismo orden) con los bordes
/// entre zonas simplificados (o suavizados) a `tol_m` metros. Cada borde se
/// rehace una sola vez y lo usan las dos zonas que lo comparten. El contorno
/// del lote y los huecos sin dosis se rehacen igual solo con `outline`; si
/// no, quedan como estaban. Con `pin_corners`, los vértices donde los
/// anillos solo se tocan quedan fijos, como los nodos.
#[cfg(test)]
pub fn reshape_coverage(features: &[&[Polygon]], tol_m: f64, mode: Reshape, outline: bool, pin_corners: bool) -> Reshaped {
    reshape_coverage_at(features, tol_m, mode, outline, pin_corners, &[])
}

/// Como [`reshape_coverage`], con los vértices de los dameros unidos
/// (ver [`sieve::join_checkerboards`]).
pub fn reshape_coverage_at(features: &[&[Polygon]], tol_m: f64, mode: Reshape, outline: bool, pin_corners: bool, joints: &[(f64, f64)]) -> Reshaped {
    let unchanged = || Reshaped { polygons: features.iter().map(|f| f.to_vec()).collect(), swapped_m2: 0.0 };
    if !(tol_m.is_finite() && tol_m > 0.0) {
        return unchanged();
    }
    let mut topo = Topology::build_with(features, pin_corners, joints);
    let mut pts = topo.pts.clone();
    let redo = |pts: &mut Vec<(f64, f64)>, edge: &Edge, t: f64| match mode {
        Reshape::Simplify => simplify_edge(pts, edge, t),
        Reshape::Smooth => smooth_edge(pts, edge, t, true),
        Reshape::SmoothDense => smooth_edge(pts, edge, t, false),
    };
    let movable = |e: &Edge| e.shared() || (outline && e.outline());
    let mut tol: Vec<f64> = topo.edges.iter().map(|e| if movable(e) { tol_m } else { 0.0 }).collect();
    let mut simp: Vec<Vec<usize>> = topo.edges.iter().zip(&tol).map(|(e, &t)| redo(&mut pts, e, t)).collect();
    // Las vueltas en que se corta algún borde no cuentan: cada corte deja
    // más bordes (hasta uno por lado), así que no pueden seguir siempre.
    let mut rounds = 0;
    while rounds < MAX_ROUNDS {
        let (bad, spots) = topo.conflicts(&pts, &simp, &tol);
        if bad.is_empty() {
            let swapped_m2 = topo
                .edges
                .iter()
                .zip(&simp)
                .filter(|(e, s)| e.verts != **s)
                .map(|(e, s)| {
                    let origin = pts[e.verts[0]];
                    let local = |ids: &[usize]| -> Vec<(f64, f64)> { ids.iter().map(|&v| geom::to_local(origin, pts[v])).collect() };
                    swapped_m2(&local(&e.verts), &local(s), e.closed)
                })
                .sum();
            return Reshaped { polygons: topo.assemble(&pts, &simp, features), swapped_m2 };
        }
        let mut split = false;
        for e in bad {
            // Un contorno que solo se cruza en algunos lugares: se corta ahí y
            // se suavizan menos solo esos tramos.
            let pieces = match spots.get(&e) {
                Some(at) if topo.edges[e].outline() => topo.split_around(e, at, tol_m),
                _ => None,
            };
            let pieces = match pieces {
                Some(p) => {
                    split = true;
                    tol.resize(topo.edges.len(), tol[e]);
                    simp.resize(topo.edges.len(), Vec::new());
                    p
                }
                None => vec![(e, true)],
            };
            for (p, crossed) in pieces {
                if crossed {
                    tol[p] /= 2.0;
                    if tol[p] < MIN_TOL_M {
                        tol[p] = 0.0;
                    }
                }
                simp[p] = redo(&mut pts, &topo.edges[p], tol[p]);
            }
        }
        if !split {
            rounds += 1;
        }
    }
    // No debería pasar: cada vuelta achica la tolerancia de algún borde.
    unchanged()
}

#[cfg(test)]
fn simplify_coverage(features: &[&[Polygon]], tol_m: f64) -> Vec<Vec<Polygon>> {
    reshape_coverage(features, tol_m, Reshape::Simplify, false, false).polygons
}

/// Diagnóstico de la topología de un mapa (solo para pruebas a mano).
#[cfg(test)]
#[allow(dead_code)] // para depurar capas a mano
pub(crate) fn diagnose(features: &[&[Polygon]], tol_m: f64) -> String {
    use std::fmt::Write;
    let topo = Topology::build(features, false);
    let mut s = String::new();
    let len_m = |ids: &[usize], closed: bool| -> f64 {
        let o = topo.pts[ids[0]];
        let l: Vec<_> = ids.iter().map(|&v| geom::to_local(o, topo.pts[v])).collect();
        let mut t: f64 = l.windows(2).map(|w| (w[1].0 - w[0].0).hypot(w[1].1 - w[0].1)).sum();
        if closed {
            t += (l[0].0 - l[l.len() - 1].0).hypot(l[0].1 - l[l.len() - 1].1);
        }
        t
    };
    let (mut shared, mut single, mut other) = ((0, 0.0), (0, 0.0), (0, 0.0));
    for e in &topo.edges {
        let l = len_m(&e.verts, e.closed);
        let slot = if e.shared() {
            &mut shared
        } else if e.users.len() == 1 {
            &mut single
        } else {
            &mut other
        };
        slot.0 += 1;
        slot.1 += l;
    }
    let _ = writeln!(s, "{} vértices, {} anillos, {} bordes", topo.pts.len(), topo.rings.len(), topo.edges.len());
    let _ = writeln!(s, "  compartidos: {} ({:.0} m)", shared.0, shared.1);
    let _ = writeln!(s, "  de una sola zona: {} ({:.0} m)", single.0, single.1);
    let _ = writeln!(s, "  otros (mismo anillo dos veces, o más de dos): {} ({:.0} m)", other.0, other.1);

    // Vértices casi iguales (a menos de 1 cm) que no se reconocieron como el mismo.
    let mut grid: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
    let cell = 1e-7; // ~1 cm
    for (i, p) in topo.pts.iter().enumerate() {
        grid.entry(((p.0 / cell).floor() as i64, (p.1 / cell).floor() as i64)).or_default().push(i);
    }
    let mut near = 0;
    for (i, p) in topo.pts.iter().enumerate() {
        let (cx, cy) = ((p.0 / cell).floor() as i64, (p.1 / cell).floor() as i64);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for &j in grid.get(&(cx + dx, cy + dy)).map(Vec::as_slice).unwrap_or(&[]) {
                    if j > i && (topo.pts[j].0 - p.0).hypot(topo.pts[j].1 - p.1) < cell {
                        near += 1;
                    }
                }
            }
        }
    }
    let _ = writeln!(s, "  pares de vértices distintos a menos de 1 cm: {near}");

    // Vértices de una zona que caen en medio de un lado de otra (uniones en T).
    let mut segs: Vec<(usize, usize)> = Vec::new();
    for (ri, r) in topo.rings.iter().enumerate() {
        if r.degenerate {
            continue;
        }
        let ids = topo.ring_ids(ri, &topo.edges.iter().map(|e| e.verts.clone()).collect::<Vec<_>>());
        for k in 0..ids.len() {
            segs.push((ids[k], ids[(k + 1) % ids.len()]));
        }
    }
    let mut seg_grid: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
    let big = 2e-5; // ~2 m
    for (si, &(a, b)) in segs.iter().enumerate() {
        let (pa, pb) = (topo.pts[a], topo.pts[b]);
        for gx in ((pa.0.min(pb.0) / big).floor() as i64)..=((pa.0.max(pb.0) / big).floor() as i64) {
            for gy in ((pa.1.min(pb.1) / big).floor() as i64)..=((pa.1.max(pb.1) / big).floor() as i64) {
                seg_grid.entry((gx, gy)).or_default().push(si);
            }
        }
    }
    let mut tees = 0;
    for (v, p) in topo.pts.iter().enumerate() {
        let key = ((p.0 / big).floor() as i64, (p.1 / big).floor() as i64);
        let hit = seg_grid.get(&key).into_iter().flatten().any(|&si| {
            let (a, b) = segs[si];
            if a == v || b == v {
                return false;
            }
            let (pa, pb) = (topo.pts[a], topo.pts[b]);
            let (lp, lb) = (geom::to_local(pa, *p), geom::to_local(pa, pb));
            let len2 = lb.0 * lb.0 + lb.1 * lb.1;
            if len2 == 0.0 {
                return false;
            }
            let t = (lp.0 * lb.0 + lp.1 * lb.1) / len2;
            let d = (lp.0 * lb.1 - lp.1 * lb.0).abs() / len2.sqrt();
            t > 1e-6 && t < 1.0 - 1e-6 && d < 0.01
        });
        if hit {
            tees += 1;
        }
    }
    let _ = writeln!(s, "  vértices sobre un lado de otra zona (uniones en T): {tees}");

    // Bordes compartidos que el control de cruces deja como estaban.
    for mode in [Reshape::Simplify, Reshape::Smooth] {
        let mut pts = topo.pts.clone();
        let redo = |pts: &mut Vec<(f64, f64)>, e: usize, t: f64| match mode {
            Reshape::Simplify => simplify_edge(pts, &topo.edges[e], t),
            Reshape::Smooth => smooth_edge(pts, &topo.edges[e], t, true),
            Reshape::SmoothDense => smooth_edge(pts, &topo.edges[e], t, false),
        };
        let mut tol: Vec<f64> = topo.edges.iter().map(|e| if e.shared() { tol_m } else { 0.0 }).collect();
        let mut simp: Vec<Vec<usize>> = (0..topo.edges.len()).map(|e| redo(&mut pts, e, tol[e])).collect();
        let mut rounds = 0;
        *WHY.lock().unwrap() = Some(Vec::new());
        for _ in 0..MAX_ROUNDS {
            let (bad, _) = topo.conflicts(&pts, &simp, &tol);
            if bad.is_empty() {
                break;
            }
            rounds += 1;
            for e in bad {
                tol[e] /= 2.0;
                if tol[e] < MIN_TOL_M {
                    tol[e] = 0.0;
                }
                simp[e] = redo(&mut pts, e, tol[e]);
            }
        }
        let log = WHY.lock().unwrap().take().unwrap_or_default();
        if mode == Reshape::Smooth {
            let mut shown = 0;
            for (e, edge) in topo.edges.iter().enumerate() {
                if edge.shared() && tol[e] == 0.0 && shown < 12 {
                    shown += 1;
                    let reasons: Vec<&String> = log.iter().filter(|(x, _)| *x == e).map(|(_, r)| r).collect();
                    let first = reasons.first().map(|r| r.as_str()).unwrap_or("?");
                    let _ = writeln!(s, "    borde {e} ({:.0} m, {} vért.): {first} [x{}]", len_m(&edge.verts, edge.closed), edge.verts.len(), reasons.len());
                }
            }
        }
        let (mut zero, mut less) = ((0, 0.0), (0, 0.0));
        for (e, edge) in topo.edges.iter().enumerate() {
            if !edge.shared() {
                continue;
            }
            let l = len_m(&edge.verts, edge.closed);
            if tol[e] == 0.0 {
                zero.0 += 1;
                zero.1 += l;
            } else if tol[e] < tol_m {
                less.0 += 1;
                less.1 += l;
            }
        }
        let _ = writeln!(
            s,
            "  {mode:?} {tol_m} m: {rounds} vueltas; quedan como estaban {} ({:.0} m), con menos tolerancia {} ({:.0} m)",
            zero.0, zero.1, less.0, less.1
        );
    }
    s
}
#[cfg(test)]
mod tests {
    use super::*;

    const STEP: f64 = 0.000009; // ~1 m

    /// Borde en escalera de `(x0, y)` a `(x0 + steps·STEP, y)`, como los de 360.
    fn stairs(x0: f64, y: f64, steps: usize) -> Vec<(f64, f64)> {
        (0..=steps).map(|i| (x0 + i as f64 * STEP, y + (i % 2) as f64 * STEP)).collect()
    }

    fn area_ha(polys: &[Polygon]) -> f64 {
        polys.iter().map(geom::polygon_area_ha).sum()
    }

    /// Dos zonas, una arriba de la otra, con el borde entre ellas en
    /// escalera de 200 m. El contorno de abajo también es escalonado.
    fn two_zones() -> (Polygon, Polygon) {
        let y0 = -38.0;
        let ym = -38.0 + 0.001;
        let y1 = -38.0 + 0.002;
        let x0 = -58.0;
        let x1 = x0 + 200.0 * STEP;
        let border = stairs(x0, ym, 200);
        // Abajo: contorno escalonado abajo, el borde compartido arriba.
        let mut south: Ring = stairs(x0, y0, 200);
        south.extend(border.iter().rev());
        south.push(south[0]);
        // Arriba: el borde compartido abajo, recto arriba.
        let mut north: Ring = border.clone();
        north.push((x1, y1));
        north.push((x0, y1));
        north.push(north[0]);
        (Polygon { outer: south, holes: vec![] }, Polygon { outer: north, holes: vec![] })
    }

    #[test]
    fn neighbors_share_the_simplified_border_and_the_outline_stays() {
        let (south, north) = two_zones();
        let input = [std::slice::from_ref(&south), std::slice::from_ref(&north)];
        let out = simplify_coverage(&input, 2.0);
        let (s, n) = (&out[0][0], &out[1][0]);
        assert!(s.vertex_count() < south.vertex_count() / 2 + 10, "{} de {}", s.vertex_count(), south.vertex_count());
        assert!(n.vertex_count() < 10, "{} vértices", n.vertex_count());
        // El borde compartido es el mismo en las dos zonas.
        let ys = |p: &Polygon| -> HashSet<(i64, i64)> {
            p.outer.iter().filter(|q| q.1 > -38.0 + 0.0005).map(|q| ((q.0 * 1e9) as i64, (q.1 * 1e9) as i64)).collect()
        };
        let border_s = ys(s);
        let border_n: HashSet<_> = ys(n).into_iter().filter(|q| (q.1 as f64) < (-38.0 + 0.0015) * 1e9).collect();
        assert_eq!(border_s, border_n);
        // El contorno escalonado de abajo quedó entero.
        for p in stairs(-58.0, -38.0, 200) {
            assert!(s.outer.contains(&p), "falta {p:?} del contorno");
        }
        // Sin huecos ni superposiciones: la suma de áreas no cambia.
        let before = area_ha(&[south.clone(), north.clone()]);
        let after = area_ha(&[s.clone(), n.clone()]);
        assert!((before - after).abs() < before * 1e-9, "{before} -> {after}");
        assert!(geom::is_simple(s) && geom::is_simple(n));
    }

    #[test]
    fn smoothing_rounds_the_shared_border_and_neighbors_still_fit() {
        let (south, north) = two_zones();
        let input = [std::slice::from_ref(&south), std::slice::from_ref(&north)];
        let out = reshape_coverage(&input, 2.0, Reshape::Smooth, false, false).polygons;
        let (s, n) = (&out[0][0], &out[1][0]);
        let key = |q: &(f64, f64)| ((q.0 * 1e9).round() as i64, (q.1 * 1e9).round() as i64);
        let mid = -38.0 + 0.0005;
        let border_s: HashSet<_> = s.outer.iter().filter(|q| q.1 > mid).map(key).collect();
        let border_n: HashSet<_> = n.outer.iter().filter(|q| q.1 < -38.0 + 0.0015).map(key).collect();
        assert_eq!(border_s, border_n);
        // La escalera de 1 m quedó como una curva por el medio de los escalones.
        let ym = -38.0 + 0.001;
        for q in n.outer.iter().filter(|q| q.1 < -38.0 + 0.0015) {
            assert!(q.1 >= ym - 1e-12 && q.1 <= ym + STEP + 1e-12, "{q:?}");
        }
        assert!(n.vertex_count() < 40, "{} vértices", n.vertex_count());
        // El contorno escalonado de abajo quedó entero.
        for p in stairs(-58.0, -38.0, 200) {
            assert!(s.outer.contains(&p), "falta {p:?} del contorno");
        }
        let before = area_ha(&[south.clone(), north.clone()]);
        let after = area_ha(&[s.clone(), n.clone()]);
        assert!((before - after).abs() < before * 1e-9, "{before} -> {after}");
        // Cada zona cambia menos que medio escalón a lo largo del borde.
        let moved = (geom::polygon_area_ha(&north) - geom::polygon_area_ha(n)).abs() * 10_000.0;
        assert!(moved < 200.0 * 0.5, "{moved} m²");
        assert!(geom::is_simple(s) && geom::is_simple(n));
    }

    /// Como `two_zones`, pero la de arriba no tiene todos los vértices del
    /// borde (sacó los alineados) y las coordenadas están redondeadas a 7
    /// decimales (~1 cm): los vértices de la de abajo quedan a unos mm de
    /// los lados de la de arriba, sin ser vértices de ella.
    #[test]
    fn smoothing_can_keep_the_vertices() {
        let (south, north) = two_zones();
        let input = [std::slice::from_ref(&south), std::slice::from_ref(&north)];
        let key = |q: &(f64, f64)| ((q.0 * 1e9).round() as i64, (q.1 * 1e9).round() as i64);
        let (mid, ym) = (-38.0 + 0.0005, -38.0 + 0.001);
        // A escala chica el remuestreo ya deja más puntos; a escala grande
        // los reparte la spline.
        for scale in [2.0, 8.0, 20.0] {
            let reduced = reshape_coverage(&input, scale, Reshape::Smooth, false, false).polygons;
            let out = reshape_coverage(&input, scale, Reshape::SmoothDense, false, false);
            let (s, n) = (&out.polygons[0][0], &out.polygons[1][0]);
            assert!(n.vertex_count() >= north.vertex_count(), "{scale}: {} de {}", n.vertex_count(), north.vertex_count());
            assert!(n.vertex_count() > reduced[1][0].vertex_count(), "{scale}");
            // Sigue siendo un solo borde, compartido.
            let border_s: HashSet<_> = s.outer.iter().filter(|q| q.1 > mid).map(key).collect();
            let border_n: HashSet<_> = n.outer.iter().filter(|q| q.1 < -38.0 + 0.0015).map(key).collect();
            assert_eq!(border_s, border_n, "{scale}");
            // Por el medio de los escalones, como sin los vértices de más.
            for q in n.outer.iter().filter(|q| q.1 < -38.0 + 0.0015) {
                assert!(q.1 >= ym - 1e-9 && q.1 <= ym + STEP + 1e-9, "{scale}: {q:?}");
            }
            let before = area_ha(&[south.clone(), north.clone()]);
            let after = area_ha(&[s.clone(), n.clone()]);
            assert!((before - after).abs() < before * 1e-9, "{scale}: {before} -> {after}");
            assert!(out.swapped_m2 < 200.0, "{scale}: {} m²", out.swapped_m2);
            assert!(geom::is_simple(s) && geom::is_simple(n), "{scale}");
        }
    }

    #[test]
    fn the_outline_can_be_smoothed_too() {
        let (south, north) = two_zones();
        let input = [std::slice::from_ref(&south), std::slice::from_ref(&north)];
        let key = |q: &(f64, f64)| ((q.0 * 1e9).round() as i64, (q.1 * 1e9).round() as i64);
        for mode in [Reshape::Simplify, Reshape::Smooth, Reshape::SmoothDense] {
            let kept = reshape_coverage(&input, 2.0, mode, false, false);
            let out = reshape_coverage(&input, 2.0, mode, true, false);
            let (s, n) = (&out.polygons[0][0], &out.polygons[1][0]);
            // El contorno escalonado de abajo ya no está entero...
            let bottom = stairs(-58.0, -38.0, 200);
            let left = bottom.iter().filter(|p| s.outer.contains(p)).count();
            assert!(left < bottom.len() / 2, "{mode:?}: quedan {left} de {}", bottom.len());
            // ... pero pasa por el medio de los escalones (lejos de las
            // esquinas, que se redondean).
            let (xa, xb) = (-58.0 + 10.0 * STEP, -58.0 + 190.0 * STEP);
            for q in s.outer.iter().filter(|q| q.1 < -38.0 + 0.0005 && q.0 > xa && q.0 < xb) {
                assert!(q.1 >= -38.0 - 1e-9 && q.1 <= -38.0 + STEP + 1e-9, "{mode:?}: {q:?}");
            }
            // El borde compartido sigue siendo uno solo (sin los costados del
            // lote, que ahora también pueden tener vértices nuevos).
            let mid = -38.0 + 0.0005;
            let inside = |q: &&(f64, f64)| q.0 > -58.0 + 1e-9 && q.0 < -58.0 + 200.0 * STEP - 1e-9;
            let border_s: HashSet<_> = s.outer.iter().filter(|q| q.1 > mid).filter(inside).map(key).collect();
            let border_n: HashSet<_> = n.outer.iter().filter(|q| q.1 < -38.0 + 0.0015).filter(inside).map(key).collect();
            // (a esta escala la escalera queda casi recta: solo sin reducir
            // vértices quedan muchos puntos)
            assert!(mode != Reshape::SmoothDense || border_s.len() > 100, "{mode:?}: {}", border_s.len());
            assert_eq!(border_s, border_n, "{mode:?}");
            assert!(geom::is_simple(s) && geom::is_simple(n), "{mode:?}");
            // El área del lote cambia poco (menos de medio escalón a lo largo
            // del contorno) y se cuenta en la superficie que cambia.
            let before = area_ha(&[south.clone(), north.clone()]) * 10_000.0;
            let after = area_ha(&[s.clone(), n.clone()]) * 10_000.0;
            assert!((before - after).abs() < 200.0, "{mode:?}: {before} -> {after}");
            assert!(out.swapped_m2 > kept.swapped_m2, "{mode:?}");
        }
        // Una zona sola: sin contorno queda igual, con contorno se suaviza.
        let alone = [std::slice::from_ref(&south)];
        assert_eq!(reshape_coverage(&alone, 4.0, Reshape::Smooth, false, false).polygons[0][0], south);
        let smooth = &reshape_coverage(&alone, 4.0, Reshape::Smooth, true, false).polygons[0][0];
        assert!(smooth.vertex_count() < south.vertex_count() / 2, "{} de {}", smooth.vertex_count(), south.vertex_count());
        assert!(geom::is_simple(smooth));
    }

    #[test]
    fn lots_drawn_apart_that_touch_still_get_their_outline_smoothed() {
        // Dos lotes dibujados por separado, sin vértices en común: el de la
        // derecha se mete 20 cm en el de la izquierda en un tramo de 20 m.
        // Los dos tienen el lado de abajo en escalera.
        let mut left = stairs(-58.0, -38.0, 100);
        left.extend([at(100.0, 100.0), at(0.0, 100.0), at(0.0, 0.0)]);
        let mut right: Ring = (0..=100).map(|i| at(99.8 + i as f64, 40.0 + (i % 2) as f64)).collect();
        right.extend([at(199.8, 60.0), at(99.8, 60.0), at(99.8, 40.0)]);
        let (a, b) = (Polygon { outer: left, holes: vec![] }, Polygon { outer: right, holes: vec![] });
        let input = [std::slice::from_ref(&a), std::slice::from_ref(&b)];
        for mode in [Reshape::Simplify, Reshape::Smooth, Reshape::SmoothDense] {
            let out = reshape_coverage(&input, 4.0, mode, true, false);
            let (sa, sb) = (&out.polygons[0][0], &out.polygons[1][0]);
            // El roce no deja todo el contorno como estaba: las escaleras
            // lejos de él se suavizan...
            for (orig, new, name) in [(&a, sa, "izquierdo"), (&b, sb, "derecho")] {
                let steps: Vec<_> = orig.outer.iter().take(101).skip(10).take(60).collect();
                let left = steps.iter().filter(|p| new.outer.contains(p)).count();
                assert!(left < steps.len() / 2, "{mode:?}, lote {name}: quedan {left} de {}", steps.len());
                assert!(geom::is_simple(new), "{mode:?}, lote {name}");
            }
            // ... y el tramo donde se tocan queda como estaba.
            for p in [at(100.0, 100.0), at(99.8, 60.0), at(99.8, 40.0)] {
                assert!(sa.outer.contains(&p) || sb.outer.contains(&p), "{mode:?}: {p:?}");
            }
        }
    }

    /// Un punto a `x`, `y` metros del origen de las pruebas.
    fn at(x: f64, y: f64) -> (f64, f64) {
        (-58.0 + x * STEP, -38.0 + y * STEP)
    }

    fn square(x: f64, y: f64, w: f64) -> Ring {
        vec![at(x, y), at(x + w, y), at(x + w, y + w), at(x, y + w), at(x, y)]
    }

    /// ¿El vértice en `p` es el extremo de algún borde (un nodo fijo)?
    fn is_pinned(topo: &Topology, p: (f64, f64)) -> bool {
        let v = topo.pts.iter().position(|&q| q == p).expect("el vértice está");
        topo.edges.iter().any(|e| !e.closed && (e.verts[0] == v || e.verts[e.verts.len() - 1] == v))
    }

    /// Una zona con un píxel aislado de otra zona que toca, por una esquina,
    /// a una tercera: como sale de un raster con conectividad 4.
    fn pixel_touching_by_a_corner() -> Vec<Polygon> {
        let corner = square(0.0, 0.0, 50.0);
        let pixel = square(50.0, 50.0, 10.0);
        let around = Polygon {
            outer: vec![at(50.0, 0.0), at(100.0, 0.0), at(100.0, 100.0), at(0.0, 100.0), at(0.0, 50.0), at(50.0, 50.0), at(50.0, 0.0)],
            holes: vec![pixel.iter().rev().copied().collect()],
        };
        vec![Polygon { outer: corner, holes: vec![] }, around, Polygon { outer: pixel, holes: vec![] }]
    }

    #[test]
    fn corner_touches_are_released_but_real_junctions_stay() {
        let v = at(50.0, 50.0);
        // Dos polígonos que se tocan solo por una esquina.
        let a = Polygon { outer: square(0.0, 0.0, 50.0), holes: vec![] };
        let b = Polygon { outer: square(50.0, 50.0, 50.0), holes: vec![] };
        let two = [std::slice::from_ref(&a), std::slice::from_ref(&b)];
        assert!(!is_pinned(&Topology::build(&two, false), v));
        assert!(is_pinned(&Topology::build(&two, true), v));
        // Un píxel aislado que toca a otra zona por una esquina.
        let polys = pixel_touching_by_a_corner();
        let input: Vec<&[Polygon]> = polys.iter().map(std::slice::from_ref).collect();
        assert!(!is_pinned(&Topology::build(&input, false), v));
        assert!(is_pinned(&Topology::build(&input, true), v));
        // Cuatro zonas distintas en cruz: es un nodo de verdad.
        let quads: Vec<Polygon> = [(0.0, 0.0), (50.0, 0.0), (50.0, 50.0), (0.0, 50.0)]
            .iter()
            .map(|&(x, y)| Polygon { outer: square(x, y, 50.0), holes: vec![] })
            .collect();
        let input: Vec<&[Polygon]> = quads.iter().map(std::slice::from_ref).collect();
        assert!(is_pinned(&Topology::build(&input, false), v));
        // Dos de una zona en diagonal y dos de otra: también (los anillos
        // doblan para lados distintos).
        let input = [&quads[0..1], &quads[1..2], &quads[2..3], &quads[3..4]];
        let diag = [vec![quads[0].clone(), quads[2].clone()], vec![quads[1].clone(), quads[3].clone()]];
        let diag: Vec<&[Polygon]> = diag.iter().map(Vec::as_slice).collect();
        assert!(is_pinned(&Topology::build(&diag, false), v));
        assert!(is_pinned(&Topology::build(&input, false), v));
    }

    #[test]
    fn a_pixel_touching_by_a_corner_does_not_hang_from_it() {
        let polys = pixel_touching_by_a_corner();
        let input: Vec<&[Polygon]> = polys.iter().map(std::slice::from_ref).collect();
        let v = at(50.0, 50.0);
        for mode in [Reshape::Smooth, Reshape::SmoothDense, Reshape::Simplify] {
            let pinned = reshape_coverage(&input, 8.0, mode, false, true).polygons;
            let out = reshape_coverage(&input, 8.0, mode, false, false).polygons;
            if mode != Reshape::Simplify {
                // Fijo, el píxel queda colgado de la esquina; suelto, no.
                assert!(pinned[2][0].outer.contains(&v), "{mode:?}");
                assert!(!out[2][0].outer.contains(&v), "{mode:?}");
            }
            // El píxel sigue siendo el hueco de la zona que lo rodea.
            let key = |q: &(f64, f64)| ((q.0 * 1e9).round() as i64, (q.1 * 1e9).round() as i64);
            let pixel: HashSet<_> = out[2][0].outer.iter().map(key).collect();
            let hole: HashSet<_> = out[1][0].holes[0].iter().map(key).collect();
            assert_eq!(pixel, hole, "{mode:?}");
            // Sin huecos ni superposiciones, y todo válido.
            let before = area_ha(&polys);
            let after = area_ha(&out.concat());
            assert!((before - after).abs() < before * 1e-9, "{mode:?}: {before} -> {after}");
            if mode == Reshape::Simplify {
                // Simplificar no achica un cuadrado: el hueco sigue tocando el
                // borde en la esquina, como en la entrada.
                assert_eq!(out[1][0], polys[1]);
            } else {
                // Suavizado, el hueco se separa del borde: nada se toca.
                for p in out.iter().flatten() {
                    assert!(geom::is_simple(p), "{mode:?}: {p:?}");
                }
            }
        }
    }

    #[test]
    fn tee_junctions_with_rounded_coordinates_are_still_shared() {
        let round = |p: (f64, f64)| ((p.0 * 1e7).round() / 1e7, (p.1 * 1e7).round() / 1e7);
        let (x0, ym) = (-58.0, -38.0 + 0.001);
        // Escalones de 2 m de alto y 4 m de largo, con un vértice en el medio
        // de cada uno que la zona de arriba no tiene (corrido 6 mm).
        let mm6 = 0.006 / 111_320.0;
        let mut border: Vec<(f64, f64)> = Vec::new();
        let mut corners: Vec<(f64, f64)> = Vec::new();
        for k in 0..25 {
            let y = ym + (k % 2) as f64 * 2.0 * STEP;
            let (a, m, b) = (x0 + 4.0 * k as f64 * STEP, x0 + (4.0 * k as f64 + 2.0) * STEP, x0 + 4.0 * (k + 1) as f64 * STEP);
            border.extend([round((a, y)), round((m, y + mm6)), round((b, y))]);
            corners.extend([round((a, y)), round((b, y))]);
        }
        let x1 = border.last().unwrap().0;
        let mut south: Ring = vec![round((x0, -38.0)), round((x1, -38.0))];
        south.extend(border.iter().rev());
        south.push(south[0]);
        let mut north: Ring = corners.clone();
        north.extend([round((x1, -38.0 + 0.002)), round((x0, -38.0 + 0.002)), corners[0]]);
        let (south, north) = (Polygon { outer: south, holes: vec![] }, Polygon { outer: north, holes: vec![] });
        let input = [std::slice::from_ref(&south), std::slice::from_ref(&north)];
        let out = reshape_coverage(&input, 8.0, Reshape::Smooth, false, false);
        let (s, n) = (&out.polygons[0][0], &out.polygons[1][0]);
        // El borde se suavizó entero y es el mismo de los dos lados.
        let key = |q: &(f64, f64)| ((q.0 * 1e9).round() as i64, (q.1 * 1e9).round() as i64);
        let border_s: HashSet<_> = s.outer.iter().filter(|q| q.1 > -38.0 + 0.0005).map(key).collect();
        let border_n: HashSet<_> = n.outer.iter().filter(|q| q.1 < -38.0 + 0.0015).map(key).collect();
        assert_eq!(border_s, border_n);
        assert!(n.vertex_count() < corners.len() / 2, "{} de {}", n.vertex_count(), corners.len());
        assert!(geom::is_simple(s) && geom::is_simple(n));
        assert!(out.swapped_m2 > 0.0);
    }

    #[test]
    fn a_sliver_ring_is_dropped_and_does_not_block_its_neighbors() {
        let (south, north) = two_zones();
        // Un "puntito" de 1 cm² sobre el borde compartido, de una tercera zona.
        let c = south.outer.iter().find(|q| q.1 > -38.0 + 0.0005).copied().unwrap();
        let d = 1e-7;
        let dot = Polygon { outer: vec![c, (c.0 + d, c.1), (c.0 + d, c.1 + d), (c.0, c.1 + d), c], holes: vec![] };
        let input = [std::slice::from_ref(&south), std::slice::from_ref(&north), std::slice::from_ref(&dot)];
        let out = reshape_coverage(&input, 2.0, Reshape::Smooth, false, false).polygons;
        // El puntito queda tal cual (la zona no se queda sin polígonos), pero
        // las vecinas se suavizan igual.
        assert!(out[1][0].vertex_count() < 40, "{} vértices", out[1][0].vertex_count());

        // Y si la zona tiene otro polígono, el puntito sale.
        let big = Polygon { outer: vec![(-57.9, -38.0), (-57.89, -38.0), (-57.89, -37.99), (-57.9, -38.0)], holes: vec![] };
        let zone3 = [dot.clone(), big.clone()];
        let input = [std::slice::from_ref(&south), std::slice::from_ref(&north), &zone3[..]];
        let out = reshape_coverage(&input, 2.0, Reshape::Smooth, false, false).polygons;
        assert_eq!(out[2], vec![big]);
    }

    #[test]
    fn a_pinch_of_the_same_ring_is_not_glued() {
        // Un anillo con un entrante angosto cuya punta queda a 3 cm de su
        // propio lado de abajo (coordenadas redondeadas): no es una T.
        let m = |x: f64, y: f64| (-58.0 + x * STEP / 38.0_f64.to_radians().cos(), -38.0 + y * STEP);
        let ring = [m(0.0, 0.0), m(10.0, 0.0), m(10.0, 10.0), m(5.05, 10.0), m(5.0, 0.03), m(4.95, 10.0), m(0.0, 10.0)];
        let pts = ring.to_vec();
        let mut seqs = vec![(0..ring.len()).collect::<Vec<usize>>(), vec![]];
        add_tee_vertices(&pts, &mut seqs);
        assert_eq!(seqs[0], (0..ring.len()).collect::<Vec<usize>>());
    }

    #[test]
    fn a_zone_alone_is_left_as_is() {
        let (south, _) = two_zones();
        let out = simplify_coverage(&[std::slice::from_ref(&south)], 5.0);
        assert_eq!(out[0][0], south);
    }

    #[test]
    fn an_island_and_its_hole_stay_identical() {
        // Zona grande con un hueco escalonado, tapado justo por una isla.
        let outer = vec![(-58.0, -38.0), (-57.99, -38.0), (-57.99, -37.99), (-58.0, -37.99), (-58.0, -38.0)];
        let mut island: Ring = stairs(-57.996, -37.996, 100);
        island.push((-57.996 + 100.0 * STEP, -37.994));
        island.extend(stairs(-57.996, -37.994, 100).into_iter().rev());
        island.push(island[0]);
        let big = Polygon { outer: outer.clone(), holes: vec![island.iter().rev().copied().collect()] };
        let small = Polygon { outer: island.clone(), holes: vec![] };
        let input = [std::slice::from_ref(&big), std::slice::from_ref(&small)];
        for mode in [Reshape::Simplify, Reshape::Smooth, Reshape::SmoothDense] {
        let out = reshape_coverage(&input, 2.0, mode, false, false).polygons;
        let hole: HashSet<_> = out[0][0].holes[0].iter().map(|p| ((p.0 * 1e9) as i64, (p.1 * 1e9) as i64)).collect();
        let isl: HashSet<_> = out[1][0].outer.iter().map(|p| ((p.0 * 1e9) as i64, (p.1 * 1e9) as i64)).collect();
        assert_eq!(hole, isl);
        if mode == Reshape::SmoothDense {
            assert!(isl.len() >= island.len() - 1, "{mode:?}: {} de {}", isl.len(), island.len());
        } else {
            assert!(isl.len() < island.len() / 4, "{mode:?}: {} de {}", isl.len(), island.len());
        }
        assert_eq!(out[0][0].outer, outer);
        let before = area_ha(&[big.clone(), small.clone()]);
        let after = area_ha(&out.concat());
        assert!((before - after).abs() < before * 1e-9, "{mode:?}: {before} -> {after}");
        }
    }

    #[test]
    fn a_big_tolerance_never_collapses_or_crosses() {
        // Zona en forma de lente (~100 m × 10 m) entre una zona de abajo y
        // una de arriba. A 20 m sus dos bordes quedarían como la misma recta
        // (la zona desaparece): tienen que simplificarse menos.
        let (x0, ym) = (-58.0, -38.0);
        let x1 = x0 + 300.0 * STEP;
        let (l, r) = ((x0 + 100.0 * STEP, ym), (x0 + 200.0 * STEP, ym));
        let lens_side = |sign: f64| -> Vec<(f64, f64)> {
            (0..=100)
                .map(|i| {
                    let bulge = 0.000045 * (std::f64::consts::PI * i as f64 / 100.0).sin();
                    let noise = if i == 0 || i == 100 { 0.0 } else { (i % 2) as f64 * STEP * 0.5 };
                    (l.0 + i as f64 * STEP, ym + sign * (bulge + noise))
                })
                .collect()
        };
        let (lower, upper) = (lens_side(-1.0), lens_side(1.0));
        let left = stairs(x0, ym, 100);
        let right = stairs(r.0, ym, 100);
        assert_eq!((left[100], right[0], lower[0], lower[100]), (l, r, l, r));

        let mut south: Ring = vec![(x0, ym - 0.002), (x1, ym - 0.002)];
        south.extend(right.iter().rev());
        south.extend(lower.iter().rev().skip(1));
        south.extend(left.iter().rev().skip(1));
        south.push(south[0]);
        let mut north: Ring = left.clone();
        north.extend(upper.iter().skip(1));
        north.extend(right.iter().skip(1));
        north.extend([(x1, ym + 0.002), (x0, ym + 0.002), left[0]]);
        let mut lens: Ring = lower.clone();
        lens.extend(upper.iter().rev().skip(1));

        let polys = [
            Polygon { outer: south, holes: vec![] },
            Polygon { outer: lens, holes: vec![] },
            Polygon { outer: north, holes: vec![] },
        ];
        let input: Vec<&[Polygon]> = polys.iter().map(std::slice::from_ref).collect();
        for mode in [Reshape::Simplify, Reshape::Smooth, Reshape::SmoothDense] {
        let out = reshape_coverage(&input, 20.0, mode, false, false).polygons;
        let before = area_ha(&polys);
        let after = area_ha(&out.concat());
        assert!((before - after).abs() < before * 1e-9, "{mode:?}: {before} -> {after}");
        for p in out.iter().flatten() {
            assert!(geom::is_simple(p), "{mode:?}: polígono inválido: {p:?}");
        }
        let (lens_before, lens_after) = (geom::polygon_area_ha(&polys[1]), geom::polygon_area_ha(&out[1][0]));
        assert!((lens_after - lens_before).abs() / lens_before <= MAX_RING_AREA_CHANGE + 1e-9, "{mode:?}: {lens_before} -> {lens_after}");
        // Los bordes largos del costado sí se simplificaron.
        if mode != Reshape::SmoothDense {
        assert!(out[0][0].vertex_count() < polys[0].vertex_count() / 2, "{mode:?}: {} de {}", out[0][0].vertex_count(), polys[0].vertex_count());
        }
        }
    }
}

