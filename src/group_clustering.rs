//! Clustering of filtered variant groups by the proteins they were found in.
//!
//! Two groups are found together in a species when they occur in exactly the same
//! proteins of that species: usually one protein, or the same set of isoforms when a
//! proteome lists several isoforms per gene. Two groups are linked when they are found
//! together in more than half of the species where both are found, and clusters are the
//! connected components of these links. A group found in several proteins can only be
//! found together with groups found in exactly the same proteins, so a region shared
//! by two paralogs cannot bridge groups that are specific to each paralog.
//!
//! Components do not depend on the order in which links are found, and clusters are
//! numbered by the position of their first group, so the result is reproducible.
use hashbrown::HashMap;

/// Marker for a species where a group is absent.
pub(crate) const ABSENT: u64 = u64::MAX;
/// Bit set on keys standing for several proteins; single-protein keys are below 2^32.
const PROTEIN_SET: u64 = 1 << 63;

/// Per-species protein key of one variant group, equal for two groups exactly when they
/// occur in the same proteins of that species: the protein ID when all occurrences fall
/// in one protein, a hash of the sorted protein IDs when they fall in several, and
/// `ABSENT` where the group was not found.
pub(crate) fn protein_keys_per_species(
    occurrences: impl IntoIterator<Item = (u16, u32)>,
    n_species: usize,
) -> Vec<u64> {
    let mut sorted: Vec<(u16, u32)> = occurrences.into_iter().collect();
    sorted.sort_unstable();
    sorted.dedup();
    let mut keys = vec![ABSENT; n_species];
    for run in sorted.chunk_by(|a, b| a.0 == b.0) {
        keys[run[0].0 as usize] = if let [(_, protein_id)] = run {
            *protein_id as u64
        } else {
            // Deterministic 64-bit mix of the sorted protein IDs; shifted so that a key
            // can neither reach `ABSENT` nor collide with a single-protein key.
            let hash = run.iter().fold(0x9E37_79B9_7F4A_7C15u64, |h, &(_, p)| {
                (h ^ p as u64)
                    .wrapping_mul(0xBF58_476D_1CE4_E5B9)
                    .rotate_left(31)
            });
            (hash >> 2) | PROTEIN_SET
        };
    }
    keys
}

fn find(parent: &mut [u32], mut x: u32) -> u32 {
    while parent[x as usize] != x {
        let grandparent = parent[parent[x as usize] as usize];
        parent[x as usize] = grandparent;
        x = grandparent;
    }
    x
}

/// Return a cluster index for every group (indexed like `proteins`), numbered from 0
/// in order of each cluster's first group.
pub(crate) fn cluster_groups_by_protein(proteins: &[Vec<u64>], n_species: usize) -> Vec<usize> {
    let n_groups = proteins.len();
    assert!(
        n_groups < u32::MAX as usize,
        "too many variant groups to cluster"
    );

    // Count, for every pair of groups, the species in which they are found together.
    // Groups are sorted by protein key within each species, so each run of equal keys
    // yields the pairs found together in that species.
    let mut together: HashMap<u64, u32> = HashMap::new();
    let mut keys: Vec<(u64, u32)> = Vec::with_capacity(n_groups);
    for sid in 0..n_species {
        keys.clear();
        keys.extend(
            proteins
                .iter()
                .enumerate()
                .filter(|(_, row)| row[sid] != ABSENT)
                .map(|(gid, row)| (row[sid], gid as u32)),
        );
        keys.sort_unstable();
        for run in keys.chunk_by(|a, b| a.0 == b.0) {
            for (i, &(_, a)) in run.iter().enumerate() {
                for &(_, b) in &run[i + 1..] {
                    *together.entry(((a as u64) << 32) | b as u64).or_insert(0) += 1;
                }
            }
        }
    }

    // Species where each group is found, as bitsets, to count the species shared by
    // a pair (the denominator of the majority rule).
    let words = n_species.div_ceil(64);
    let mut present = vec![0u64; n_groups * words];
    for (gid, row) in proteins.iter().enumerate() {
        for (sid, &protein) in row.iter().enumerate() {
            if protein != ABSENT {
                present[gid * words + sid / 64] |= 1u64 << (sid % 64);
            }
        }
    }

    // Link pairs found in the same protein in more than half of their shared species.
    let mut parent: Vec<u32> = (0..n_groups as u32).collect();
    for (&pair, &count) in &together {
        let a = (pair >> 32) as usize;
        let b = (pair & 0xFFFF_FFFF) as usize;
        let shared: u32 = present[a * words..(a + 1) * words]
            .iter()
            .zip(&present[b * words..(b + 1) * words])
            .map(|(x, y)| (x & y).count_ones())
            .sum();
        if 2 * count > shared {
            let (ra, rb) = (find(&mut parent, a as u32), find(&mut parent, b as u32));
            if ra != rb {
                parent[ra.max(rb) as usize] = ra.min(rb);
            }
        }
    }

    // Number clusters by their first group so the output order is reproducible.
    let mut cluster_of_root: HashMap<u32, usize> = HashMap::new();
    (0..n_groups as u32)
        .map(|gid| {
            let root = find(&mut parent, gid);
            let next = cluster_of_root.len();
            *cluster_of_root.entry(root).or_insert(next)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const A: u64 = ABSENT;

    fn keys(rows: &[&[(u16, u32)]], n_species: usize) -> Vec<Vec<u64>> {
        rows.iter()
            .map(|occ| protein_keys_per_species(occ.iter().copied(), n_species))
            .collect()
    }

    #[test]
    fn protein_keys_match_exactly_when_protein_sets_match() {
        let a = protein_keys_per_species([(0, 5), (0, 5), (1, 3), (1, 2), (2, 7)], 4);
        let b = protein_keys_per_species([(1, 2), (1, 3), (1, 2), (0, 5)], 4);
        let c = protein_keys_per_species([(1, 2), (1, 4)], 4);
        assert_eq!((a[0], a[2], a[3]), (5, 7, A));
        assert!(a[1] & PROTEIN_SET != 0 && a[1] != A);
        assert_eq!(a[1], b[1]);
        assert_ne!(a[1], c[1]);
    }

    #[test]
    fn groups_sharing_proteins_cluster_and_others_stay_apart() {
        // Groups 0 and 2 share proteins in every species; 1 and 3 likewise.
        let proteins = vec![
            vec![1, 1, 4],
            vec![2, 3, 5],
            vec![1, 1, 4],
            vec![2, 3, 5],
            vec![9, 9, 9],
        ];
        assert_eq!(cluster_groups_by_protein(&proteins, 3), vec![0, 1, 0, 1, 2]);
    }

    #[test]
    fn majority_is_strict_over_species_where_both_groups_are_found() {
        // Together in 2 of 3 shared species (species 3 lacks group 0): linked.
        let linked = vec![vec![1, 1, 1, A], vec![1, 1, 2, 1]];
        assert_eq!(cluster_groups_by_protein(&linked, 4), vec![0, 0]);
        // Together in 1 of 2 shared species: exactly 50%, not linked.
        let tied = vec![vec![1, 1, A], vec![1, 2, 1]];
        assert_eq!(cluster_groups_by_protein(&tied, 3), vec![0, 1]);
    }

    #[test]
    fn groups_in_the_same_isoforms_cluster() {
        // Each species lists two or three isoforms of one gene; groups 0 and 1 occur in
        // all isoforms, group 2 in a different gene.
        let proteins = keys(
            &[
                &[(0, 10), (0, 11), (1, 20), (1, 21), (1, 22)],
                &[(0, 11), (0, 10), (1, 22), (1, 21), (1, 20)],
                &[(0, 30), (1, 40)],
            ],
            2,
        );
        assert_eq!(cluster_groups_by_protein(&proteins, 2), vec![0, 0, 1]);
    }

    #[test]
    fn multi_protein_group_does_not_bridge_two_proteins() {
        // Group 1 sits in two paralogs (proteins 1 and 2) in most species and in a
        // single paralog, once each, in the last two; groups 0 and 2 are in different
        // paralogs and must not be joined through group 1.
        let mut rows: Vec<Vec<(u16, u32)>> = vec![Vec::new(); 3];
        for sid in 0..5u16 {
            rows[0].push((sid, 1));
            rows[2].push((sid, 2));
            match sid {
                3 => rows[1].push((sid, 1)),
                4 => rows[1].push((sid, 2)),
                _ => rows[1].extend([(sid, 1), (sid, 2)]),
            }
        }
        let refs: Vec<&[(u16, u32)]> = rows.iter().map(Vec::as_slice).collect();
        let proteins = keys(&refs, 5);
        assert_eq!(cluster_groups_by_protein(&proteins, 5), vec![0, 1, 2]);
    }

    #[test]
    fn clusters_are_numbered_by_first_group_whatever_the_link_order() {
        let proteins = vec![vec![7], vec![3], vec![7], vec![3], vec![5]];
        assert_eq!(cluster_groups_by_protein(&proteins, 1), vec![0, 1, 0, 1, 2]);
        // More than 64 species exercises multi-word presence bitsets.
        let wide = vec![vec![1; 130], vec![2; 130], vec![1; 130]];
        assert_eq!(cluster_groups_by_protein(&wide, 130), vec![0, 1, 0]);
    }
}
