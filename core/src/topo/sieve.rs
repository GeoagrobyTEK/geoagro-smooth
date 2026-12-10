//! Área mínima: antes de suavizar, las manchas más chicas que el mínimo se
//! juntan con la vecina con la que comparten más borde (como el sieve de
//! GDAL sobre el raster). Un mapa por cuantiles de píxeles grandes queda
//! lleno de píxeles sueltos, y cada esquina donde se tocan tres o cuatro
//! zonas es un nodo fijo: los bordes quedan como lados rectos de píxel que
//! no hay forma de curvar. Sin esas manchas quedan menos nodos y bordes más
//! largos.
//!
//! Se van juntando de a una, siempre la más chica primero: una mancha que se
//! junta con otra chica puede seguir siendo chica y juntarse de nuevo. Si
//! la mancha separaba dos partes de la misma zona, esas partes se disuelven
//! en una. Los polígonos que no cambian quedan tal cual; los que reciben
//! manchas se rearman con los lados que no comparten con ellas.
//!
//! También acá: los dameros de dos zonas, que se resuelven uniendo el par
//! con más área antes de suavizar (ver [`join_checkerboards`]).

use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};

use super::Topology;
use crate::geom::{self, Polygon, Ring};

pub(crate) struct Sieved {
    pub(crate) zones: Vec<Vec<Polygon>>,
    /// Superficie que cambió de zona, en m².
    pub(crate) moved_m2: f64,
}

/// Lado de un anillo recorrido con el polígono a la izquierda.
type Seg = (usize, usize);

/// Las zonas con las manchas de menos de `min_area_m2` juntadas con su
/// vecina; `None` si no hay ninguna que juntar.
pub(crate) fn sieve(features: &[&[Polygon]], min_area_m2: f64) -> Option<Sieved> {
    if min_area_m2.is_nan() || min_area_m2 <= 0.0 {
        return None;
    }
    let topo = Topology::build(features, true);
    let pts = &topo.pts;
    let base: Vec<Vec<usize>> = topo.edges.iter().map(|e| e.verts.clone()).collect();
    let np = topo.polygons.len();

    // Por polígono: zona, número dentro de la zona, área y lados (con el
    // polígono a la izquierda: exterior antihorario, huecos horarios).
    let mut zone = Vec::with_capacity(np);
    let mut index_in_zone = Vec::with_capacity(np);
    let mut area = Vec::with_capacity(np);
    let mut segs: Vec<Vec<Seg>> = Vec::with_capacity(np);
    for (outer, holes) in &topo.polygons {
        let r = &topo.rings[*outer];
        zone.push(r.feature);
        index_in_zone.push(r.polygon);
        let poly = &features[r.feature][r.polygon];
        area.push(geom::polygon_area_m2(poly));
        let mut s = Vec::new();
        if !r.degenerate {
            for &ri in std::iter::once(outer).chain(holes) {
                if topo.rings[ri].degenerate {
                    continue;
                }
                let mut ids = topo.ring_ids(ri, &base);
                let ccw = signed_area(&ids.iter().map(|&v| pts[v]).collect::<Vec<_>>()) > 0.0;
                if ccw != (ri == *outer) {
                    ids.reverse();
                }
                let n = ids.len();
                s.extend((0..n).map(|i| (ids[i], ids[(i + 1) % n])));
            }
        }
        segs.push(s);
    }

    // Cuánto borde comparte cada par de polígonos (en metros).
    let mut users: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (p, s) in segs.iter().enumerate() {
        for &(a, b) in s {
            users.entry((a.min(b), a.max(b))).or_default().push(p);
        }
    }
    let mut nbr: Vec<HashMap<usize, f64>> = vec![HashMap::new(); np];
    for (&(a, b), us) in &users {
        if let [p, q] = us[..] {
            if p != q {
                let (x, y) = geom::to_local(pts[a], pts[b]);
                let len = x.hypot(y);
                *nbr[p].entry(q).or_default() += len;
                *nbr[q].entry(p).or_default() += len;
            }
        }
    }

    // Juntar, la más chica primero. `group[p]`: el polígono que absorbió a p
    // (él mismo si sigue entero).
    let mut group: Vec<usize> = (0..np).collect();
    let mut heap: BinaryHeap<Reverse<(u64, usize)>> = BinaryHeap::new();
    let key = |a: f64| a.to_bits(); // áreas >= 0: el orden de los bits es el de los números
    for p in 0..np {
        if !segs[p].is_empty() && area[p] < min_area_m2 {
            heap.push(Reverse((key(area[p]), p)));
        }
    }
    let mut moved_m2 = 0.0;
    let mut merged = false;
    while let Some(Reverse((k, g))) = heap.pop() {
        if group[g] != g || k != key(area[g]) {
            continue; // ya absorbido, o creció desde que se encoló
        }
        // La vecina con la que comparte más borde; si empatan, la más grande.
        let Some((&n, _)) = nbr[g].iter().max_by(|(&a, la), (&b, lb)| la.total_cmp(lb).then(area[a].total_cmp(&area[b])).then(b.cmp(&a))) else {
            continue; // aislada: queda como está
        };
        merged = true;
        if zone[g] != zone[n] {
            moved_m2 += area[g];
        }
        absorb(g, n, &mut group, &mut area, &mut nbr);
        // Sin la mancha, la vecina puede quedar pegada a otra parte de su
        // misma zona (la mancha las separaba): se disuelven en una.
        loop {
            let same: Vec<usize> = nbr[n].keys().copied().filter(|&m| zone[m] == zone[n]).collect();
            if same.is_empty() {
                break;
            }
            same.into_iter().for_each(|m| absorb(m, n, &mut group, &mut area, &mut nbr));
        }
        if area[n] < min_area_m2 {
            heap.push(Reverse((key(area[n]), n)));
        }
    }
    if !merged {
        return None;
    }
    let root = |mut p: usize| {
        while group[p] != p {
            p = group[p];
        }
        p
    };
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); np];
    for p in 0..np {
        members[root(p)].push(p);
    }

    let mut zones: Vec<Vec<Polygon>> = vec![Vec::new(); features.len()];
    for p in 0..np {
        match members[p].len() {
            0 => {} // absorbido por otro
            1 => zones[zone[p]].push(features[zone[p]][index_in_zone[p]].clone()),
            _ => zones[zone[p]].extend(rebuild(pts, members[p].iter().flat_map(|&m| segs[m].iter().copied()))),
        }
    }
    Some(Sieved { zones, moved_m2 })
}

// ---------------------------------------------------------------------
// Dameros
// ---------------------------------------------------------------------
//
// Donde dos zonas se tocan en damero (cuatro partes alrededor de un vértice,
// las de cada zona en diagonal) el vértice no se puede soltar sin elegir:
// si se separan las de una zona, las de la otra quedan unidas por la
// esquina. Se elige unir el par con más área: sus dos polígonos pasan a ser
// uno, con el anillo pasando dos veces por el vértice, y al suavizar se abre
// un cuello ahí mientras las otras dos partes se separan.

pub(crate) struct Joined {
    pub(crate) zones: Vec<Vec<Polygon>>,
    /// Los vértices por donde se unieron (para separar los anillos que
    /// sigan pasando dos veces por ellos después de suavizar).
    pub(crate) at: Vec<(f64, f64)>,
    /// Los vértices por los que un anillo unido pasa dos veces: esos y
    /// otras esquinas donde las partes unidas también se tocaban (ahí el
    /// vértice queda fijo). Después de suavizar se separan ahí.
    pub(crate) split: Vec<(f64, f64)>,
}

/// Las zonas con los pares de cada damero de dos zonas unidos por la
/// esquina; `None` si no hay ningún damero.
pub(crate) fn join_checkerboards(features: &[&[Polygon]]) -> Option<Joined> {
    let topo = Topology::build(features, true);
    let pts = &topo.pts;
    let base: Vec<Vec<usize>> = topo.edges.iter().map(|e| e.verts.clone()).collect();
    let mut ring_poly = vec![usize::MAX; topo.rings.len()];
    for (p, (outer, holes)) in topo.polygons.iter().enumerate() {
        ring_poly[*outer] = p;
        holes.iter().for_each(|&h| ring_poly[h] = p);
    }
    let area: Vec<f64> = topo
        .polygons
        .iter()
        .map(|(o, _)| {
            let r = &topo.rings[*o];
            geom::polygon_area_m2(&features[r.feature][r.polygon])
        })
        .collect();

    // Vértices de cada anillo, y por vértice: (anillo, anterior, siguiente).
    let mut ids: Vec<Vec<usize>> = vec![Vec::new(); topo.rings.len()];
    let mut at: HashMap<usize, Vec<(usize, usize, usize)>> = HashMap::new();
    for (ri, r) in topo.rings.iter().enumerate() {
        if r.degenerate {
            continue;
        }
        let s = topo.ring_ids(ri, &base);
        let n = s.len();
        for i in 0..n {
            at.entry(s[i]).or_default().push((ri, s[(i + n - 1) % n], s[(i + 1) % n]));
        }
        ids[ri] = s;
    }

    // Los dameros, y qué par unir en cada uno.
    let mut verts: Vec<usize> = at.keys().copied().collect();
    verts.sort_unstable();
    let mut pairs: Vec<(usize, Vec<(usize, usize)>)> = Vec::new();
    for v in verts {
        let occ = &at[&v];
        if occ.len() != 4 || occ.iter().any(|o| o.1 == o.2) {
            continue;
        }
        let rings: std::collections::HashSet<usize> = occ.iter().map(|o| o.0).collect();
        let sides: std::collections::HashSet<usize> = occ.iter().flat_map(|o| [o.1, o.2]).collect();
        if rings.len() != 4 || sides.len() != 4 {
            continue;
        }
        let shares = |i: usize, j: usize| {
            let (a, b) = (occ[i], occ[j]);
            a.1 == b.1 || a.1 == b.2 || a.2 == b.1 || a.2 == b.2
        };
        let Some(d) = (1..4).find(|&j| !shares(0, j)) else { continue };
        let others: Vec<usize> = (1..4).filter(|&j| j != d).collect();
        let (e, f) = (others[0], others[1]);
        let zone = |i: usize| topo.rings[occ[i].0].feature;
        if shares(e, f) || zone(0) != zone(d) || zone(e) != zone(f) || zone(0) == zone(e) {
            continue;
        }
        // Solo se unen dos exteriores de polígonos distintos.
        let can = |i: usize, j: usize| {
            let (ri, rj) = (occ[i].0, occ[j].0);
            topo.rings[ri].hole.is_none() && topo.rings[rj].hole.is_none() && ring_poly[ri] != ring_poly[rj]
        };
        let score = |i: usize, j: usize| area[ring_poly[occ[i].0]] + area[ring_poly[occ[j].0]];
        // Primero el par con más área; el otro, por si ese ya quedó unido por
        // otro damero.
        let mut options: Vec<(usize, usize)> = [(0, d), (e, f)].into_iter().filter(|&(i, j)| can(i, j)).collect();
        options.sort_by(|&(a, b), &(c, g)| score(c, g).total_cmp(&score(a, b)));
        if !options.is_empty() {
            pairs.push((v, options.into_iter().map(|(i, j)| (occ[i].0, occ[j].0)).collect()));
        }
    }
    if pairs.is_empty() {
        return None;
    }

    // Unir: el exterior de cada grupo, antihorario, se empalma en el vértice.
    let np = topo.polygons.len();
    let mut group: Vec<usize> = (0..np).collect();
    let find = |group: &[usize], mut p: usize| {
        while group[p] != p {
            p = group[p];
        }
        p
    };
    let mut outer: Vec<Option<Vec<usize>>> = vec![None; np];
    let mut joined_at = Vec::new();
    for (v, options) in pairs {
        // Un par ya unido por otro lado no se vuelve a unir acá: encerraría a
        // la otra zona.
        let mut groups = options.iter().map(|&(ra, rb)| (find(&group, ring_poly[ra]), find(&group, ring_poly[rb])));
        let Some((pa, pb)) = groups.find(|(pa, pb)| pa != pb) else { continue };
        let seq = |p: usize| {
            outer[p].clone().unwrap_or_else(|| {
                let mut s = ids[topo.polygons[p].0].clone();
                if signed_area(&s.iter().map(|&i| pts[i]).collect::<Vec<_>>()) < 0.0 {
                    s.reverse();
                }
                s
            })
        };
        let (a, b) = (seq(pa), seq(pb));
        let (Some(ia), Some(ib)) = (a.iter().position(|&x| x == v), b.iter().position(|&x| x == v)) else { continue };
        let mut m: Vec<usize> = a[ia..].iter().chain(&a[..ia]).copied().collect();
        m.extend(b[ib..].iter().chain(&b[..ib]));
        outer[pa] = Some(m);
        outer[pb] = None;
        group[pb] = pa;
        joined_at.push(pts[v]);
    }

    let mut members: Vec<Vec<usize>> = vec![Vec::new(); np];
    for p in 0..np {
        members[find(&group, p)].push(p);
    }
    let mut zones: Vec<Vec<Polygon>> = vec![Vec::new(); features.len()];
    for p in 0..np {
        let r = &topo.rings[topo.polygons[p].0];
        let original = |q: usize| {
            let r = &topo.rings[topo.polygons[q].0];
            &features[r.feature][r.polygon]
        };
        match &outer[p] {
            _ if members[p].is_empty() => {}
            Some(m) if members[p].len() > 1 => zones[r.feature].push(Polygon {
                outer: geom::closed(&m.iter().map(|&i| pts[i]).collect::<Vec<_>>()),
                holes: members[p].iter().flat_map(|&q| original(q).holes.iter().cloned()).collect(),
            }),
            _ => zones[r.feature].push(original(p).clone()),
        }
    }
    // Cualquier vértice por el que un anillo unido pase dos veces: los
    // dameros, y otras esquinas donde las dos partes también se tocaban.
    let mut split = Vec::new();
    for m in outer.iter().flatten() {
        let mut seen = std::collections::HashSet::new();
        split.extend(m.iter().filter(|&&v| !seen.insert(v)).map(|&v| pts[v]));
    }
    Some(Joined { zones, at: joined_at, split })
}

/// Separa los exteriores que pasan dos veces por uno de los vértices `at`
/// (un damero unido cuyo cuello no se abrió al suavizar, o uno que quedó
/// fijo): cada vuelta que gira como el anillo es un polígono, y la que gira
/// al revés (encierra a la otra zona) un hueco del que la contiene.
pub(crate) fn split_pinches(zones: &mut [Vec<Polygon>], at: &[(f64, f64)]) {
    if at.is_empty() {
        return;
    }
    let key = |p: &(f64, f64)| ((p.0 * super::QUANTUM).round() as i64, (p.1 * super::QUANTUM).round() as i64);
    let at: std::collections::HashSet<(i64, i64)> = at.iter().map(key).collect();
    for polys in zones.iter_mut() {
        let mut out: Vec<Polygon> = Vec::with_capacity(polys.len());
        for p in polys.drain(..) {
            let mut open = p.outer.clone();
            if open.len() >= 2 && open.first() == open.last() {
                open.pop();
            }
            let mut loops: Vec<Ring> = Vec::new();
            let mut todo = vec![open];
            while let Some(r) = todo.pop() {
                let mut first: HashMap<(i64, i64), usize> = HashMap::new();
                let hit = r.iter().enumerate().find_map(|(j, q)| {
                    if !at.contains(&key(q)) {
                        return None;
                    }
                    first.insert(key(q), j).map(|i| (i, j))
                });
                match hit {
                    Some((i, j)) => {
                        todo.push(r[i..j].to_vec());
                        todo.push(r[j..].iter().chain(&r[..i]).copied().collect());
                    }
                    None => loops.push(r),
                }
            }
            if loops.len() == 1 {
                out.push(p);
                continue;
            }
            let sign = signed_area(&p.outer).signum();
            let (outers, inner): (Vec<Ring>, Vec<Ring>) = loops.into_iter().partition(|l| signed_area(l).signum() == sign);
            let start = out.len();
            out.extend(outers.iter().map(|l| Polygon { outer: geom::closed(l), holes: vec![] }));
            let areas: Vec<f64> = out[start..].iter().map(|q| geom::ring_area_m2(&q.outer)).collect();
            for h in inner.iter().map(|l| geom::closed(l)).chain(p.holes) {
                let on = |l: &Ring| l.iter().map(key).collect::<std::collections::HashSet<_>>();
                let inside = |k: usize| {
                    let o = on(&out[k].outer);
                    h.iter().find(|q| !o.contains(&key(q))).is_some_and(|&q| geom::point_in_ring(q, &out[k].outer))
                };
                // El exterior más chico que lo contiene.
                let k = (start..out.len()).filter(|&k| inside(k)).min_by(|&a, &b| areas[a - start].total_cmp(&areas[b - start]));
                match k {
                    Some(k) => out[k].holes.push(h),
                    None if out.len() > start => out[start].holes.push(h),
                    None => out.push(Polygon { outer: h, holes: vec![] }),
                }
            }
        }
        *polys = out;
    }
}

/// El polígono (o grupo) `g` pasa a ser parte de `n`: su área y sus
/// vecinas.
fn absorb(g: usize, n: usize, group: &mut [usize], area: &mut [f64], nbr: &mut [HashMap<usize, f64>]) {
    area[n] += area[g];
    group[g] = n;
    for (m, len) in std::mem::take(&mut nbr[g]) {
        nbr[m].remove(&g);
        if m != n {
            *nbr[n].entry(m).or_default() += len;
            *nbr[m].entry(n).or_default() += len;
        }
    }
}

/// Área con signo (en grados², positiva si el anillo es antihorario).
fn signed_area(r: &[(f64, f64)]) -> f64 {
    let n = r.len();
    (0..n).map(|i| r[i].0 * r[(i + 1) % n].1 - r[(i + 1) % n].0 * r[i].1).sum::<f64>() / 2.0
}

/// Los polígonos que forman los lados de varios polígonos juntos: los lados
/// que comparten dos de ellos (recorridos en sentidos opuestos) se van, y
/// los que quedan se encadenan en anillos.
fn rebuild(pts: &[(f64, f64)], all: impl Iterator<Item = Seg>) -> Vec<Polygon> {
    let mut count: HashMap<Seg, i32> = HashMap::new();
    for (a, b) in all {
        let back = count.entry((b, a)).or_default();
        if *back > 0 {
            *back -= 1;
        } else {
            *count.entry((a, b)).or_default() += 1;
        }
    }
    let mut segs: Vec<Seg> = count.into_iter().flat_map(|(s, c)| std::iter::repeat_n(s, c.max(0) as usize)).collect();
    segs.sort_unstable(); // mismo resultado en cada corrida
    let mut from: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, &(a, _)) in segs.iter().enumerate() {
        from.entry(a).or_default().push(i);
    }

    // Encadenar. Donde un vértice tiene más de una salida (partes que se
    // tocan por una esquina) se dobla lo más posible a la izquierda: así
    // cada parte cierra su propio anillo, como píxeles unidos por la esquina.
    let mut used = vec![false; segs.len()];
    let mut rings: Vec<Vec<usize>> = Vec::new();
    for start in 0..segs.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let mut ring = vec![segs[start].0];
        let mut cur = start;
        loop {
            let (a, b) = segs[cur];
            let din = geom::to_local(pts[a], pts[b]);
            let turn = |i: usize| {
                let dout = geom::to_local(pts[b], pts[segs[i].1]);
                (din.0 * dout.1 - din.1 * dout.0).atan2(din.0 * dout.0 + din.1 * dout.1)
            };
            let next = from[&b]
                .iter()
                .copied()
                .filter(|&i| !used[i] || i == start)
                .max_by(|&i, &j| turn(i).total_cmp(&turn(j)));
            match next {
                Some(i) if i != start => {
                    used[i] = true;
                    ring.push(b);
                    cur = i;
                }
                _ => break,
            }
        }
        // Si las partes que se tocan en una esquina están unidas por otro
        // lado, el anillo pasa dos veces por ella: rodea una bahía de otra
        // zona con la boca en esa esquina. Se parte ahí: la vuelta de afuera
        // queda como exterior y la bahía como hueco que toca el borde.
        let mut todo = vec![ring];
        while let Some(r) = todo.pop() {
            let mut first: HashMap<usize, usize> = HashMap::new();
            match r.iter().enumerate().find_map(|(j, &v)| first.insert(v, j).map(|i| (i, j))) {
                Some((i, j)) => {
                    todo.push(r[i..j].to_vec());
                    todo.push(r[j..].iter().chain(&r[..i]).copied().collect());
                }
                None if r.len() >= 3 => rings.push(r),
                None => {}
            }
        }
    }

    // Exteriores (antihorarios) y huecos (horarios), cada hueco en el
    // exterior más chico que lo contiene.
    let coords = |r: &[usize]| -> Ring { r.iter().map(|&v| pts[v]).collect() };
    let mut outers: Vec<(Ring, f64, Polygon)> = Vec::new();
    let mut holes: Vec<Vec<usize>> = Vec::new();
    for r in rings {
        let c = coords(&r);
        if signed_area(&c) > 0.0 {
            let a = geom::ring_area_m2(&c);
            outers.push((c.clone(), a, Polygon { outer: geom::closed(&c), holes: vec![] }));
        } else {
            holes.push(r);
        }
    }
    for h in holes {
        let c = coords(&h);
        let inside = |o: &Ring| {
            let on: std::collections::HashSet<(u64, u64)> = o.iter().map(|p| (p.0.to_bits(), p.1.to_bits())).collect();
            c.iter().find(|p| !on.contains(&(p.0.to_bits(), p.1.to_bits()))).is_some_and(|&p| geom::point_in_ring(p, o))
        };
        let best = (0..outers.len()).filter(|&i| inside(&outers[i].0)).min_by(|&i, &j| outers[i].1.total_cmp(&outers[j].1));
        match best {
            Some(i) => outers[i].2.holes.push(geom::closed(&c)),
            // No debería pasar: mejor un polígono de más que perder el hueco.
            None => outers.push((c.clone(), 0.0, Polygon { outer: geom::closed(&c), holes: vec![] })),
        }
    }
    outers.into_iter().map(|(_, _, p)| p).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Píxel de 10 m en la columna `c`, fila `r`.
    fn px(c: f64, r: f64) -> Polygon {
        let at = |x: f64, y: f64| (-61.0 + x * 0.0001, -36.0 + y * 0.00009);
        Polygon { outer: vec![at(c, r), at(c + 1.0, r), at(c + 1.0, r + 1.0), at(c, r + 1.0), at(c, r)], holes: vec![] }
    }

    fn total_m2(zones: &[Vec<Polygon>]) -> f64 {
        zones.iter().flatten().map(geom::polygon_area_m2).sum()
    }

    #[test]
    fn a_single_pixel_fills_the_hole_it_sat_in() {
        // A: un marco de 3×3 píxeles con un hueco en el medio; B: el píxel del medio.
        let mut frame = px(0.0, 0.0);
        frame.outer = vec![px(0.0, 0.0).outer[0], px(2.0, 0.0).outer[1], px(2.0, 2.0).outer[2], px(0.0, 2.0).outer[3], px(0.0, 0.0).outer[0]];
        frame.holes = vec![px(1.0, 1.0).outer];
        let zones = vec![vec![frame], vec![px(1.0, 1.0)]];
        let slices: Vec<&[Polygon]> = zones.iter().map(Vec::as_slice).collect();
        let out = sieve(&slices, 150.0).expect("el píxel se junta");
        assert_eq!(out.zones[0].len(), 1);
        assert!(out.zones[0][0].holes.is_empty());
        assert!(out.zones[1].is_empty());
        let px_m2 = geom::polygon_area_m2(&px(1.0, 1.0));
        assert!((out.moved_m2 - px_m2).abs() < 1e-6);
        assert!((total_m2(&out.zones) - total_m2(&zones)).abs() < 1e-3);
        // Por debajo del área del píxel no se toca nada.
        assert!(sieve(&slices, px_m2 * 0.9).is_none());
    }

    #[test]
    fn goes_to_the_neighbor_with_the_longest_border() {
        // Fila: A A B C, y C también abajo de B (B comparte 1 lado con A y 2 con C).
        let a = Polygon { outer: vec![px(0.0, 1.0).outer[0], px(1.0, 1.0).outer[1], px(1.0, 1.0).outer[2], px(0.0, 1.0).outer[3], px(0.0, 1.0).outer[0]], holes: vec![] };
        let c_poly = Polygon {
            outer: vec![px(2.0, 0.0).outer[0], px(3.0, 0.0).outer[1], px(3.0, 1.0).outer[2], px(3.0, 1.0).outer[3], px(3.0, 1.0).outer[0], px(2.0, 0.0).outer[3], px(2.0, 0.0).outer[0]],
            holes: vec![],
        };
        // C: los píxeles (2,0), (3,0) y (3,1) en L.
        let zones = [vec![a], vec![px(2.0, 1.0)], vec![c_poly]];
        let slices: Vec<&[Polygon]> = zones.iter().map(Vec::as_slice).collect();
        let out = sieve(&slices, 150.0).expect("B se junta");
        assert!(out.zones[1].is_empty());
        assert_eq!(out.zones[0], zones[0], "A no cambia");
        assert_eq!(out.zones[2].len(), 1);
        assert!((geom::polygon_area_m2(&out.zones[2][0]) - 4.0 * geom::polygon_area_m2(&px(0.0, 0.0))).abs() < 1e-3);
    }

    /// Rectángulo de píxeles de (x0, y0) a (x1, y1), con un vértice por píxel.
    fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Polygon {
        let at = |x: f64, y: f64| (-61.0 + x * 0.0001, -36.0 + y * 0.00009);
        let mut r = Vec::new();
        let mut x = x0;
        while x < x1 { r.push(at(x, y0)); x += 1.0; }
        let mut y = y0;
        while y < y1 { r.push(at(x1, y)); y += 1.0; }
        while x > x0 { r.push(at(x, y1)); x -= 1.0; }
        while y > y0 { r.push(at(x0, y)); y -= 1.0; }
        r.push(r[0]);
        Polygon { outer: r, holes: vec![] }
    }

    #[test]
    fn a_checkerboard_joins_the_bigger_pair_and_parts_the_other() {
        // Verde arriba a la izquierda (más grande) y abajo a la derecha;
        // amarillo en las otras dos. Se tocan en (5, 5).
        let green = vec![rect(-5.0, 5.0, 5.0, 10.0), rect(5.0, 0.0, 10.0, 5.0)];
        let yellow = vec![rect(5.0, 5.0, 10.0, 10.0), rect(0.0, 0.0, 5.0, 5.0)];
        let zones = vec![green, yellow];
        let v = (-61.0 + 5.0 * 0.0001, -36.0 + 5.0 * 0.00009);
        let run = |pin_corners: bool, mode: crate::Mode| {
            let opts = crate::Options { pin_corners, mode, ..crate::Options::default() };
            crate::smooth_coverage_with(&zones, 20.0, opts).unwrap().zones
        };
        let touches = |p: &Polygon| p.outer.iter().any(|q| (q.0 - v.0).abs() < 1e-12 && (q.1 - v.1).abs() < 1e-12);
        let out = run(false, crate::Mode::Smooth);
        assert_eq!(out[0].len(), 1, "los verdes quedan unidos");
        assert_eq!(out[1].len(), 2, "los amarillos separados");
        assert!(out.iter().flatten().all(|p| !touches(p) && geom::is_simple(p)));
        assert!((total_m2(&out) - total_m2(&zones)).abs() < 1e-6 * total_m2(&zones));
        // Con las esquinas fijas, o al simplificar, queda todo como antes.
        for out in [run(true, crate::Mode::Smooth), run(false, crate::Mode::Simplify)] {
            assert_eq!((out[0].len(), out[1].len()), (2, 2));
            assert!(out.iter().flatten().all(touches));
        }
        // Si el par amarillo es más grande, se unen los amarillos.
        let zones = vec![vec![rect(0.0, 5.0, 5.0, 10.0), rect(5.0, 0.0, 10.0, 5.0)], vec![rect(5.0, 5.0, 15.0, 10.0), rect(0.0, 0.0, 5.0, 5.0)]];
        let out = crate::smooth_coverage_with(&zones, 20.0, crate::Options::default()).unwrap().zones;
        assert_eq!((out[0].len(), out[1].len()), (2, 1));
    }

    /// Polígono por las esquinas dadas (en píxeles, lados horizontales o
    /// verticales), con un vértice por píxel.
    fn walk(corners: &[(f64, f64)]) -> Polygon {
        let at = |x: f64, y: f64| (-61.0 + x * 0.0001, -36.0 + y * 0.00009);
        let mut r = Vec::new();
        for (k, &(x0, y0)) in corners.iter().enumerate() {
            let (x1, y1) = corners[(k + 1) % corners.len()];
            let n = (x1 - x0).abs().max((y1 - y0).abs()) as usize;
            for i in 0..n {
                let t = i as f64 / n as f64;
                r.push(at(x0 + (x1 - x0) * t, y0 + (y1 - y0) * t));
            }
        }
        r.push(r[0]);
        Polygon { outer: r, holes: vec![] }
    }

    #[test]
    fn two_parts_touching_at_two_corners_join_once() {
        // Bloques de 5 píxeles. Verde: A en (0,1) y B en C alrededor de (1,1);
        // amarillo en (0,0), (1,1) y (0,2). A y B se tocan en (5,5) y (5,10).
        let a = walk(&[(0.0, 5.0), (5.0, 5.0), (5.0, 10.0), (0.0, 10.0)]);
        let b = walk(&[(5.0, 0.0), (15.0, 0.0), (15.0, 15.0), (5.0, 15.0), (5.0, 10.0), (10.0, 10.0), (10.0, 5.0), (5.0, 5.0)]);
        let y = |c: f64, r: f64| walk(&[(c * 5.0, r * 5.0), (c * 5.0 + 5.0, r * 5.0), (c * 5.0 + 5.0, r * 5.0 + 5.0), (c * 5.0, r * 5.0 + 5.0)]);
        let zones = vec![vec![a, b], vec![y(0.0, 0.0), y(1.0, 1.0), y(0.0, 2.0)]];
        let out = crate::smooth_coverage_with(&zones, 15.0, crate::Options::default()).unwrap().zones;
        // Los verdes se unen en una esquina; en la otra, los amarillos.
        assert_eq!((out[0].len(), out[1].len()), (1, 2));
        for p in out.iter().flatten() {
            assert!(geom::is_simple(p), "{p:?}");
            for r in std::iter::once(&p.outer).chain(&p.holes) {
                let distinct: std::collections::HashSet<_> = r[1..].iter().map(|q| (q.0.to_bits(), q.1.to_bits())).collect();
                assert_eq!(distinct.len(), r.len() - 1, "un anillo pasa dos veces por un vértice");
            }
        }
        assert!((total_m2(&out) - total_m2(&zones)).abs() < 1e-6 * total_m2(&zones));
    }

    #[test]
    fn parts_of_a_zone_left_touching_are_dissolved() {
        // A a los dos lados de una franja de B de 1 píxel de ancho.
        let zones = vec![vec![rect(0.0, 0.0, 3.0, 3.0), rect(4.0, 0.0, 7.0, 3.0)], vec![rect(3.0, 0.0, 4.0, 3.0)]];
        let slices: Vec<&[Polygon]> = zones.iter().map(Vec::as_slice).collect();
        let px_m2 = geom::polygon_area_m2(&px(0.0, 0.0));
        let out = sieve(&slices, 3.5 * px_m2).expect("la franja se junta");
        assert!(out.zones[1].is_empty());
        assert_eq!(out.zones[0].len(), 1, "las dos partes de A quedan en una");
        assert!(out.zones[0][0].holes.is_empty());
        assert!((geom::polygon_area_m2(&out.zones[0][0]) - total_m2(&zones)).abs() < 1e-6 * total_m2(&zones));
    }

    #[test]
    fn patches_that_touch_no_one_stay() {
        let zones = [vec![px(0.0, 0.0)], vec![px(5.0, 5.0)]];
        let slices: Vec<&[Polygon]> = zones.iter().map(Vec::as_slice).collect();
        assert!(sieve(&slices, 1000.0).is_none());
    }

    #[test]
    fn parts_joined_by_a_corner_come_out_as_separate_rings() {
        // Dos cuadrados que se tocan por una esquina, como un solo grupo.
        let pts = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (2.0, 1.0), (2.0, 2.0), (1.0, 2.0)];
        let segs = [(0, 1), (1, 2), (2, 3), (3, 0), (2, 4), (4, 5), (5, 6), (6, 2)];
        let polys = rebuild(&pts, segs.iter().copied());
        assert_eq!(polys.len(), 2);
        assert!(polys.iter().all(|p| p.outer.len() == 5 && p.holes.is_empty()));
    }

    #[test]
    fn a_bay_with_its_mouth_at_a_corner_comes_out_as_a_hole() {
        // Siete píxeles alrededor de (1,1)-(2,2), que solo se abre al
        // exterior por la esquina (1,1): un exterior y un hueco que lo toca.
        let id = |x: usize, y: usize| y * 4 + x;
        let pts: Vec<(f64, f64)> = (0..16).map(|i| ((i % 4) as f64, (i / 4) as f64)).collect();
        let cells = [(0, 1), (0, 2), (1, 2), (2, 2), (2, 1), (2, 0), (1, 0)];
        let segs = cells.iter().flat_map(|&(x, y)| {
            let r = [id(x, y), id(x + 1, y), id(x + 1, y + 1), id(x, y + 1)];
            (0..4).map(move |k| (r[k], r[(k + 1) % 4]))
        });
        let polys = rebuild(&pts, segs);
        assert_eq!(polys.len(), 1);
        assert_eq!(polys[0].holes.len(), 1);
        for r in std::iter::once(&polys[0].outer).chain(&polys[0].holes) {
            let distinct: std::collections::HashSet<_> = r[1..].iter().map(|q| (q.0.to_bits(), q.1.to_bits())).collect();
            assert_eq!(distinct.len(), r.len() - 1);
        }
        assert_eq!(polys[0].holes[0].len(), 5);
    }

    #[test]
    fn a_grid_keeps_its_area_and_drops_the_specks() {
        // Tablero de 12×12 píxeles en 3 zonas con un patrón irregular.
        let mut zones: Vec<Vec<Polygon>> = vec![Vec::new(); 3];
        for r in 0..12 {
            for c in 0..12 {
                let z = ((c * 7 + r * 3 + (c * r) % 5) / 4) % 3;
                zones[z].push(px(c as f64, r as f64));
            }
        }
        // Píxeles de la misma zona sin disolver: cada uno es una mancha de 1 píxel.
        let slices: Vec<&[Polygon]> = zones.iter().map(Vec::as_slice).collect();
        let px_m2 = geom::polygon_area_m2(&px(0.0, 0.0));
        let out = sieve(&slices, 3.5 * px_m2).expect("hay manchas");
        assert!((total_m2(&out.zones) - total_m2(&zones)).abs() < 1e-3 * total_m2(&zones));
        for p in out.zones.iter().flatten() {
            assert!(geom::polygon_area_m2(p) > 3.4 * px_m2, "queda una mancha de {} m²", geom::polygon_area_m2(p));
            assert!(geom::is_simple(p));
        }
        // Y se puede suavizar después.
        let opts = crate::Options { min_area_m2: 3.5 * px_m2, ..crate::Options::default() };
        let done = crate::smooth_coverage_with(&zones, 10.0, opts).unwrap();
        assert!(done.swapped_area_m2 >= out.moved_m2);
    }
}
