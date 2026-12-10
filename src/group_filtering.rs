//! Final raw group filtering and alignment construction.
use anyhow::Result;
use hashbrown::{HashMap, HashSet};
use rayon::{prelude::*, ThreadPoolBuilder};

use crate::group_clustering::{cluster_groups_by_protein, protein_keys_per_species};
use crate::group_extraction::{BlockArena, RawGroup};
use crate::group_sorting::{consensus_rows_by_isolate, RawDirectCandidate, SortedGroups};
use crate::recode::Alphabet;

/// Fully assembled result returned to the CLI layer before writing files.
pub(crate) struct AlignmentResult {
    /// Species names in the same row order as `concat`.
    pub(crate) species_names: Vec<String>,
    /// Concatenated alignment rows, one byte vector per species.
    pub(crate) concat: Vec<Vec<u8>>,
    /// Partition intervals as `(start, end, length)` in zero-based inclusive coordinates.
    pub(crate) partitions: Vec<(usize, usize, usize)>,
    /// Consensus protein label for each partition.
    pub(crate) partition_names: Vec<String>,
    /// One-based protein cluster of each partition; partitions of a cluster are adjacent.
    pub(crate) partition_clusters: Vec<usize>,
}

struct CandidateGroup {
    /// Flattened per-species amino-acid rows after retained-column projection.
    rows: Vec<u8>,
    /// Number of retained columns in each flattened row.
    kept_len: usize,
    /// Consensus protein name for the partition table.
    name: String,
    /// Per-species protein key used for clustering (see `protein_keys_per_species`).
    proteins: Vec<u64>,
}

#[inline]
fn is_missing_or_ambiguous(b: u8) -> bool {
    b == b'-' || b == b'X'
}

fn majority_state_consensus(rows: &[Vec<u8>], len: usize, alphabet: Alphabet) -> Vec<Option<u8>> {
    let mut consensus = vec![None; len];
    debug_assert!(alphabet.n_states() <= 32);
    for c in 0..len {
        let mut counts = [0usize; 32];
        for row in rows {
            let b = row[c];
            if is_missing_or_ambiguous(b) {
                continue;
            }
            let state = alphabet.encode(b);
            if state != 255 {
                counts[state as usize] += 1;
            }
        }

        let mut best_state = None;
        let mut best_count = 0usize;
        for (state, &count) in counts.iter().enumerate() {
            if count > best_count {
                best_state = Some(state as u8);
                best_count = count;
            }
        }
        consensus[c] = best_state;
    }
    consensus
}

fn mask_rows_with_long_divergence(
    rows: &mut [Vec<u8>],
    consensus: &[Option<u8>],
    mask: usize,
    alphabet: Alphabet,
) {
    if mask == 0 {
        return;
    }

    for row in rows {
        let mut consecutive_diffs = 0usize;
        let mut should_mask = false;
        for (&row_aa, &consensus_state) in row.iter().zip(consensus) {
            let Some(consensus_state) = consensus_state else {
                consecutive_diffs = 0;
                continue;
            };

            if is_missing_or_ambiguous(row_aa) {
                consecutive_diffs = 0;
                continue;
            }

            let row_state = alphabet.encode(row_aa);
            if row_state == 255 {
                consecutive_diffs = 0;
                continue;
            }

            if row_state == consensus_state {
                consecutive_diffs = 0;
            } else {
                consecutive_diffs += 1;
                if consecutive_diffs >= mask {
                    should_mask = true;
                    break;
                }
            }
        }
        if should_mask {
            row.fill(b'X');
        }
    }
}

fn is_polymorphic_column(rows: &[Vec<u8>], col: usize, alphabet: Alphabet) -> bool {
    let mut first_observed = None;
    for row in rows {
        let b = row[col];
        if is_missing_or_ambiguous(b) {
            continue;
        }
        let state = alphabet.encode(b);
        if state == 255 {
            continue;
        }
        match first_observed {
            None => first_observed = Some(state),
            Some(first) if first != state => return true,
            Some(_) => {}
        }
    }
    false
}

fn has_minimum_presence(rows: &[Vec<u8>], col: usize, min_needed: usize) -> bool {
    let present = rows
        .iter()
        .filter(|r| !is_missing_or_ambiguous(r[col]))
        .count();
    present >= min_needed
}

fn consensus_protein_name(group: &RawGroup, protein_names: &[Vec<String>]) -> String {
    // Build a majority-rule label from all non-empty protein names supporting this
    // variant group. A word is retained when it occurs in at least 50% of names.
    // Retained words are then ordered by their average position across the original
    // names in which they occur, so prefixes/suffixes keep their natural location
    // even when the first observed protein name has a different wording.
    let mut occurrences: Vec<_> = group.occurrences.iter().collect();
    occurrences.sort_by_key(|occurrence| (occurrence.sid, occurrence.protein_id));
    let names: Vec<&str> = occurrences
        .into_iter()
        .filter_map(|occurrence| {
            protein_names
                .get(occurrence.sid as usize)
                .and_then(|names| names.get(occurrence.protein_id as usize))
        })
        .map(|name| name.trim())
        .filter(|name| !name.is_empty())
        .collect();

    if names.is_empty() {
        return String::new();
    }

    #[derive(Clone, Copy, Debug)]
    struct WordStats {
        count: usize,
        position_sum: usize,
        first_seen_order: usize,
    }

    let mut word_stats: HashMap<&str, WordStats> = HashMap::new();
    let mut next_seen_order = 0usize;
    let mut seen_in_name: HashSet<&str> = HashSet::new();

    for name in &names {
        // Count each word at most once per protein name, matching the majority-rule
        // definition across names rather than across repeated words within one name.
        // If a word appears more than once in the same name, keep its first position.
        // The set is reused across names to avoid one allocation per name.
        seen_in_name.clear();
        for (position, word) in name.split_whitespace().enumerate() {
            if !seen_in_name.insert(word) {
                continue;
            }

            word_stats
                .entry(word)
                .and_modify(|stats| {
                    stats.count += 1;
                    stats.position_sum += position;
                })
                .or_insert_with(|| {
                    let stats = WordStats {
                        count: 1,
                        position_sum: position,
                        first_seen_order: next_seen_order,
                    };
                    next_seen_order += 1;
                    stats
                });
        }
    }

    let mut majority_words: Vec<(&str, WordStats)> = word_stats
        .into_iter()
        .filter(|(_, stats)| stats.count.saturating_mul(2) >= names.len())
        .collect();

    majority_words.sort_unstable_by(|(word_a, stats_a), (word_b, stats_b)| {
        // Compare average positions exactly as fractions:
        // stats_a.position_sum / stats_a.count vs stats_b.position_sum / stats_b.count.
        (stats_a.position_sum * stats_b.count)
            .cmp(&(stats_b.position_sum * stats_a.count))
            .then_with(|| stats_a.first_seen_order.cmp(&stats_b.first_seen_order))
            .then_with(|| word_a.cmp(word_b))
    });

    majority_words
        .into_iter()
        .map(|(word, _)| word)
        .collect::<Vec<_>>()
        .join(" ")
}

#[allow(clippy::too_many_arguments)]
fn build_candidate_group(
    raw: RawDirectCandidate,
    arena: &BlockArena,
    protein_names: &[Vec<String>],
    n: usize,
    _k: usize,
    constant: usize,
    min_needed: usize,
    mask: usize,
    alphabet: Alphabet,
) -> Option<CandidateGroup> {
    let name = consensus_protein_name(&raw.group, protein_names);
    let stored_len = raw.middle_len + constant;
    let mut rows = consensus_rows_by_isolate(&raw.group, arena, n, stored_len);
    let mid_start = 0;
    let mid_end = raw.middle_len;
    if mid_end <= mid_start {
        return None;
    }
    if mask > 0 {
        let consensus = majority_state_consensus(&rows, stored_len, alphabet);
        mask_rows_with_long_divergence(&mut rows, &consensus, mask, alphabet);
    }

    // Retain only original middle columns satisfying the missing-data
    // frequency threshold, then trim that retained middle to the first and
    // last polymorphic columns in state amino-acid space. Constant
    // right-anchor context is appended afterwards and cannot determine or
    // rescue middle polymorphism.
    let mut retained_middle = Vec::new();
    for c in mid_start..mid_end {
        if has_minimum_presence(&rows, c, min_needed) {
            retained_middle.push(c);
        }
    }
    if retained_middle.is_empty() {
        return None;
    }
    let first_poly_idx = retained_middle
        .iter()
        .position(|&c| is_polymorphic_column(&rows, c, alphabet));
    let last_poly_idx = retained_middle
        .iter()
        .rposition(|&c| is_polymorphic_column(&rows, c, alphabet));
    let (Some(first_poly_idx), Some(last_poly_idx)) = (first_poly_idx, last_poly_idx) else {
        return None;
    };
    let mut keep_cols: Vec<usize> = retained_middle[first_poly_idx..=last_poly_idx].to_vec();

    for c in mid_end..stored_len {
        if has_minimum_presence(&rows, c, min_needed) {
            keep_cols.push(c);
        }
    }

    let kept_len = keep_cols.len();
    let mut kept_rows = Vec::with_capacity(n * kept_len);
    for row in &rows {
        kept_rows.extend(keep_cols.iter().map(|&c| row[c]));
    }

    let proteins = protein_keys_per_species(
        raw.group
            .occurrences
            .iter()
            .map(|occurrence| (occurrence.sid, occurrence.protein_id)),
        n,
    );

    Some(CandidateGroup {
        rows: kept_rows,
        kept_len,
        name,
        proteins,
    })
}

pub(crate) fn filter_groups(
    sorted: SortedGroups,
    min_freq: f32,
    constant: usize,
    mask: usize,
    num_threads: usize,
) -> Result<AlignmentResult> {
    let SortedGroups {
        species_names,
        arena,
        raw_candidates,
        protein_names,
        k,
        constant: stored_constant,
        min_needed: _stored_min_needed,
        n_species: n,
        alphabet,
    } = sorted;
    debug_assert_eq!(constant, stored_constant);
    let min_needed = (min_freq * n as f32).ceil() as usize;
    let mut partitions = Vec::new();
    let mut names = Vec::new();
    let mut pos = 0usize;
    // Stage 7: build consensus rows only for non-overlapping raw groups, then
    // apply biological/column filters and construct final alignment candidates.
    // Per-group filtering is independent, but the accepted candidates must be
    // restored to raw-candidate order before the order-dependent concatenation
    // and partition construction below.
    let n_threads = num_threads.max(1);
    let pool = ThreadPoolBuilder::new().num_threads(n_threads).build()?;
    let mut candidates: Vec<(usize, CandidateGroup)> = pool.install(|| {
        raw_candidates
            .into_par_iter()
            .enumerate()
            .filter_map(|(idx, raw)| {
                build_candidate_group(
                    raw,
                    &arena,
                    &protein_names,
                    n,
                    k,
                    constant,
                    min_needed,
                    mask,
                    alphabet,
                )
                .map(|candidate| (idx, candidate))
            })
            .collect()
    });
    candidates.sort_unstable_by_key(|(idx, _)| *idx);
    let mut candidates: Vec<CandidateGroup> = candidates
        .into_iter()
        .map(|(_, candidate)| candidate)
        .collect();
    // Stage 8: cluster the retained groups by shared proteins, then make each cluster
    // contiguous. Clusters are numbered by their first group in raw-candidate order and
    // the stable sort keeps that order within clusters. Protein IDs are released before
    // the alignment is assembled.
    let proteins: Vec<Vec<u64>> = candidates
        .iter_mut()
        .map(|cand| std::mem::take(&mut cand.proteins))
        .collect();
    let cluster_ids = cluster_groups_by_protein(&proteins, n);
    drop(proteins);
    let mut candidates: Vec<(usize, CandidateGroup)> =
        cluster_ids.into_iter().zip(candidates).collect();
    candidates.sort_by_key(|(cluster, _)| *cluster);
    let final_len: usize = candidates.iter().map(|(_, cand)| cand.kept_len).sum();
    let mut concat = vec![Vec::with_capacity(final_len); n];
    let mut clusters = Vec::with_capacity(candidates.len());
    // Stage 9: append retained columns to every species row and record partitions.
    for (cluster, cand) in candidates {
        let blen = cand.kept_len;
        for (sid, row_out) in concat.iter_mut().enumerate().take(n) {
            let start = sid * blen;
            row_out.extend_from_slice(&cand.rows[start..start + blen]);
        }
        partitions.push((pos, pos + blen - 1, blen));
        names.push(cand.name);
        clusters.push(cluster + 1);
        pos += blen;
    }
    Ok(AlignmentResult {
        species_names,
        concat,
        partitions,
        partition_names: names,
        partition_clusters: clusters,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::group_extraction::{BlockArena, BlockOccurrence};
    use crate::group_sorting::RawDirectCandidate;

    #[test]
    fn exact_minimum_presence_is_retained_without_float_rounding() {
        let mut rows = vec![vec![b'A']; 17];
        rows.extend(vec![vec![b'-']; 3]);

        assert!(has_minimum_presence(&rows, 0, 17));
        assert!(!has_minimum_presence(&rows, 0, 18));
    }

    fn candidate(rows: &[&[u8]], arena: &mut BlockArena, constant: usize) -> RawDirectCandidate {
        let mut group = RawGroup::default();
        for (sid, &aa) in rows.iter().enumerate() {
            let sequence_id = group
                .sequences
                .iter()
                .position(|&block| arena.get(block) == aa)
                .unwrap_or_else(|| {
                    group.sequences.push(arena.push(aa).unwrap());
                    group.sequences.len() - 1
                }) as u32;
            group.occurrences.push(BlockOccurrence {
                sid: sid as u16,
                protein_id: sid as u32,
                sequence_id,
            });
        }
        RawDirectCandidate {
            key: (1, 2),
            coverage: rows.len(),
            middle_len: rows[0].len() - constant,
            group,
        }
    }

    fn sorted(rows: &[&[u8]]) -> SortedGroups {
        sorted_with_layout(rows, 1, 0)
    }

    fn sorted_with_k(rows: &[&[u8]], k: usize) -> SortedGroups {
        sorted_with_layout(rows, k, k)
    }

    fn sorted_with_layout(rows: &[&[u8]], k: usize, constant: usize) -> SortedGroups {
        let mut arena = BlockArena::new();
        let raw_candidates = vec![candidate(rows, &mut arena, constant)];
        SortedGroups {
            arena,
            species_names: (0..rows.len())
                .map(|sid| format!("species_{sid}"))
                .collect(),
            raw_candidates,
            protein_names: vec![vec!["protein".to_string()]; rows.len()],
            k,
            constant,
            min_needed: 1,
            n_species: rows.len(),
            alphabet: Alphabet::new(Some(crate::RecodeScheme::SR6)),
        }
    }

    #[test]
    fn majority_state_consensus_ignores_missing_invalid_and_ties_by_state_value() {
        let rows = vec![b"AAX".to_vec(), b"DDB".to_vec(), b"D--".to_vec()];

        assert_eq!(
            majority_state_consensus(&rows, 3, Alphabet::new(Some(crate::RecodeScheme::SR6))),
            vec![Some(1), Some(0), None]
        );
    }

    #[test]
    fn polymorphism_respects_selected_alphabet() {
        let rows = vec![b"A".to_vec(), b"P".to_vec()];
        assert!(is_polymorphic_column(&rows, 0, Alphabet::new(None)));
        assert!(!is_polymorphic_column(
            &rows,
            0,
            Alphabet::new(Some(crate::RecodeScheme::SR6))
        ));
    }

    #[test]
    fn aa20_consensus_and_polymorphism_handle_high_sparse_states() {
        let alphabet = Alphabet::new(None);
        let rows = vec![b"VWY".to_vec(), b"VWY".to_vec(), b"YWV".to_vec()];
        assert_eq!(
            majority_state_consensus(&rows, 3, alphabet),
            vec![Some(21), Some(22), Some(24)]
        );
        assert!(is_polymorphic_column(&rows, 0, alphabet));
        assert!(!is_polymorphic_column(&rows[..2], 2, alphabet));

        let mut divergent = vec![b"YWV".to_vec()];
        mask_rows_with_long_divergence(
            &mut divergent,
            &[Some(21), Some(22), Some(24)],
            1,
            alphabet,
        );
        assert_eq!(divergent[0], b"XXX");
    }

    #[test]
    fn masking_respects_selected_alphabet() {
        let consensus = vec![Some(0); 3];
        let mut aa20_rows = vec![b"PPP".to_vec()];
        mask_rows_with_long_divergence(&mut aa20_rows, &consensus, 3, Alphabet::new(None));
        assert_eq!(aa20_rows[0], b"XXX");

        let mut sr6_rows = vec![b"PPP".to_vec()];
        mask_rows_with_long_divergence(
            &mut sr6_rows,
            &consensus,
            3,
            Alphabet::new(Some(crate::RecodeScheme::SR6)),
        );
        assert_eq!(sr6_rows[0], b"PPP");
    }

    #[test]
    fn protein_name_consensus_is_independent_of_merge_order() {
        let occurrences = vec![
            BlockOccurrence {
                sid: 0,
                protein_id: 0,
                sequence_id: 0,
            },
            BlockOccurrence {
                sid: 1,
                protein_id: 0,
                sequence_id: 1,
            },
            BlockOccurrence {
                sid: 2,
                protein_id: 0,
                sequence_id: 0,
            },
            BlockOccurrence {
                sid: 3,
                protein_id: 0,
                sequence_id: 1,
            },
        ];
        let group = RawGroup {
            sequences: Vec::new(),
            occurrences: occurrences.clone(),
        };
        let reversed = RawGroup {
            sequences: Vec::new(),
            occurrences: occurrences.into_iter().rev().collect(),
        };
        let names = vec!["p0 alpha", "p1 beta", "p2 beta", "p3 alpha"]
            .into_iter()
            .map(|name| vec![name.to_string()])
            .collect::<Vec<_>>();
        assert_eq!(consensus_protein_name(&group, &names), "alpha beta");
        assert_eq!(
            consensus_protein_name(&group, &names),
            consensus_protein_name(&reversed, &names)
        );
    }

    #[test]
    fn same_state_differences_are_not_masked() {
        let consensus = vec![Some(0); 5];
        let mut rows = vec![b"PPPPP".to_vec()];

        mask_rows_with_long_divergence(
            &mut rows,
            &consensus,
            3,
            Alphabet::new(Some(crate::RecodeScheme::SR6)),
        );

        assert_eq!(rows[0], b"PPPPP".to_vec());
    }

    #[test]
    fn fewer_than_mask_consecutive_state_differences_are_not_masked() {
        let consensus = vec![Some(0); 5];
        let mut rows = vec![b"ADDAA".to_vec()];

        mask_rows_with_long_divergence(
            &mut rows,
            &consensus,
            3,
            Alphabet::new(Some(crate::RecodeScheme::SR6)),
        );

        assert_eq!(rows[0], b"ADDAA".to_vec());
    }

    #[test]
    fn exactly_mask_consecutive_state_differences_mask_entire_row() {
        let consensus = vec![Some(0); 5];
        let mut rows = vec![b"ADDDA".to_vec()];

        mask_rows_with_long_divergence(
            &mut rows,
            &consensus,
            3,
            Alphabet::new(Some(crate::RecodeScheme::SR6)),
        );

        assert_eq!(rows[0], b"XXXXX".to_vec());
    }

    #[test]
    fn missing_ambiguous_and_invalid_positions_break_difference_runs() {
        let consensus = vec![Some(0); 9];
        let mut rows = vec![b"DDAD-DXBD".to_vec()];

        mask_rows_with_long_divergence(
            &mut rows,
            &consensus,
            3,
            Alphabet::new(Some(crate::RecodeScheme::SR6)),
        );

        assert_eq!(rows[0], b"DDAD-DXBD".to_vec());
    }

    #[test]
    fn consensus_positions_without_valid_state_break_difference_runs() {
        let consensus = vec![Some(0), Some(0), None, Some(0), Some(0)];
        let mut rows = vec![b"DDDDA".to_vec()];

        mask_rows_with_long_divergence(
            &mut rows,
            &consensus,
            3,
            Alphabet::new(Some(crate::RecodeScheme::SR6)),
        );

        assert_eq!(rows[0], b"DDDDA".to_vec());
    }

    #[test]
    fn mask_zero_returns_without_changing_rows() {
        let consensus = vec![Some(0); 5];
        let mut rows = vec![b"DDDDD".to_vec()];

        mask_rows_with_long_divergence(
            &mut rows,
            &consensus,
            0,
            Alphabet::new(Some(crate::RecodeScheme::SR6)),
        );

        assert_eq!(rows[0], b"DDDDD".to_vec());
    }

    #[test]
    fn retained_middle_starts_at_first_retained_polymorphic_column() {
        let rows = &[b"ACCEF".as_slice(), b"ACCHF", b"ACCEF", b"ACCHF"];
        let result = filter_groups(sorted(rows), 1.0, 0, 0, 1).unwrap();

        assert_eq!(result.partitions, vec![(0, 0, 1)]);
        assert_eq!(result.concat[0], b"E".to_vec());
        assert_eq!(result.concat[1], b"H".to_vec());
        assert_eq!(result.concat[2], b"E".to_vec());
        assert_eq!(result.concat[3], b"H".to_vec());
    }

    #[test]
    fn retained_middle_trims_past_raw_only_polymorphism() {
        let rows = &[b"AAPCF".as_slice(), b"APDCF", b"AAPCF", b"APDCF"];
        let result = filter_groups(sorted(rows), 1.0, 0, 0, 1).unwrap();

        assert_eq!(result.partitions, vec![(0, 0, 1)]);
        assert_eq!(result.concat[0], b"P".to_vec());
        assert_eq!(result.concat[1], b"D".to_vec());
        assert_eq!(result.concat[2], b"P".to_vec());
        assert_eq!(result.concat[3], b"D".to_vec());
    }

    #[test]
    fn ambiguous_x_does_not_create_early_polymorphism() {
        let rows = &[b"ACCEF".as_slice(), b"ACCHF", b"AXCEF", b"ACXHF"];
        let result = filter_groups(sorted(rows), 0.75, 0, 0, 1).unwrap();

        assert_eq!(result.partitions, vec![(0, 0, 1)]);
        assert_eq!(result.concat[0], b"E".to_vec());
        assert_eq!(result.concat[1], b"H".to_vec());
        assert_eq!(result.concat[2], b"E".to_vec());
        assert_eq!(result.concat[3], b"H".to_vec());
    }

    #[test]
    fn discards_when_only_retained_middle_columns_are_conserved() {
        let rows = &[b"ACCEF".as_slice(), b"ACCDF", b"ACC-F", b"ACC-F"];
        let result = filter_groups(sorted(rows), 0.75, 0, 0, 1).unwrap();

        assert!(result.partitions.is_empty());
        assert!(result.concat.iter().all(Vec::is_empty));
    }

    #[test]
    fn right_anchor_tail_is_appended_after_polymorphic_middle() {
        let rows = &[b"ACEFT".as_slice(), b"ACHFT", b"ACEFT", b"ACHFT"];
        let result = filter_groups(sorted_with_layout(rows, 1, 1), 1.0, 1, 0, 1).unwrap();

        assert_eq!(result.partitions, vec![(0, 1, 2)]);
        assert_eq!(result.concat[0], b"ET".to_vec());
        assert_eq!(result.concat[1], b"HT".to_vec());
        assert_eq!(result.concat[2], b"ET".to_vec());
        assert_eq!(result.concat[3], b"HT".to_vec());
    }

    #[test]
    fn polymorphic_right_anchor_tail_cannot_rescue_conserved_middle() {
        let rows = &[b"ACCD".as_slice(), b"ACCE", b"ACCD", b"ACCE"];
        let result = filter_groups(sorted_with_layout(rows, 1, 1), 1.0, 1, 0, 1).unwrap();

        assert!(result.partitions.is_empty());
        assert!(result.concat.iter().all(Vec::is_empty));
    }

    #[test]
    fn discards_when_only_raw_polymorphic_middle_column_fails_missingness() {
        let rows = &[b"ACGT".as_slice(), b"ADGT", b"A-GT", b"A-GT"];
        let result = filter_groups(sorted(rows), 0.75, 0, 0, 1).unwrap();

        assert!(result.partitions.is_empty());
        assert!(result.concat.iter().all(Vec::is_empty));
    }

    #[test]
    fn retains_group_with_retained_polymorphic_middle_column() {
        let rows = &[b"ACGT".as_slice(), b"ADGT", b"ACGT", b"ADGT"];
        let result = filter_groups(sorted_with_layout(rows, 1, 1), 0.75, 1, 0, 1).unwrap();

        assert_eq!(result.partitions, vec![(0, 1, 2)]);
        assert_eq!(result.concat[0], b"CT".to_vec());
        assert_eq!(result.concat[1], b"DT".to_vec());
        assert_eq!(result.concat[2], b"CT".to_vec());
        assert_eq!(result.concat[3], b"DT".to_vec());
    }

    #[test]
    fn constant_tail_cannot_rescue_without_retained_polymorphic_middle() {
        let rows = &[b"AC-T".as_slice(), b"AD-T", b"A--T", b"A--T"];
        let result = filter_groups(sorted_with_layout(rows, 1, 1), 0.75, 1, 0, 1).unwrap();

        assert!(result.partitions.is_empty());
        assert!(result.concat.iter().all(Vec::is_empty));
    }

    #[test]
    fn middle_is_trimmed_on_both_sides_before_appending_constants() {
        let rows = &[b"QFCPQRRR".as_slice(), b"QDCDQRRR"];
        let result = filter_groups(sorted_with_k(rows, 3), 1.0, 3, 0, 1).unwrap();

        assert_eq!(result.partitions, vec![(0, 5, 6)]);
        assert_eq!(result.concat[0], b"FCPRRR".to_vec());
        assert_eq!(result.concat[1], b"DCDRRR".to_vec());
    }

    #[test]
    fn final_middle_column_before_constants_is_polymorphic() {
        let rows = &[b"QFCPQRRR".as_slice(), b"QDCDQRRR"];
        let result = filter_groups(sorted_with_k(rows, 3), 1.0, 3, 0, 1).unwrap();
        let tail_keep = 3;
        let middle_len = result.partitions[0].2 - tail_keep;
        let trimmed_rows: Vec<Vec<u8>> = result
            .concat
            .iter()
            .map(|row| row[..middle_len].to_vec())
            .collect();

        assert!(is_polymorphic_column(
            &trimmed_rows,
            middle_len - 1,
            Alphabet::new(Some(crate::RecodeScheme::SR6))
        ));
        assert_eq!(result.concat[0][middle_len - 1], b'P');
        assert_eq!(result.concat[1][middle_len - 1], b'D');
    }

    #[test]
    fn missingness_filtering_happens_before_polymorphic_trimming() {
        let rows = &[b"AFCPR".as_slice(), b"ADCDR", b"A-CPR", b"A-CDR"];
        let result = filter_groups(sorted(rows), 0.75, 0, 0, 1).unwrap();

        assert_eq!(result.partitions, vec![(0, 0, 1)]);
        assert_eq!(result.concat[0], b"P".to_vec());
        assert_eq!(result.concat[1], b"D".to_vec());
        assert_eq!(result.concat[2], b"P".to_vec());
        assert_eq!(result.concat[3], b"D".to_vec());
    }

    #[test]
    fn raw_amino_acid_differences_in_same_state_do_not_count_as_polymorphism() {
        let rows = &[b"AACA".as_slice(), b"APCA"];
        let result = filter_groups(sorted(rows), 1.0, 0, 0, 1).unwrap();

        assert!(result.partitions.is_empty());
        assert!(result.concat.iter().all(Vec::is_empty));
    }

    #[test]
    fn gaps_and_x_are_ignored_when_detecting_polymorphism() {
        let rows = &[b"ACPR".as_slice(), b"AXPR", b"A-DR", b"ACDR"];
        let result = filter_groups(sorted(rows), 0.5, 0, 0, 1).unwrap();

        assert_eq!(result.partitions, vec![(0, 0, 1)]);
        assert_eq!(result.concat[0], b"P".to_vec());
        assert_eq!(result.concat[1], b"P".to_vec());
        assert_eq!(result.concat[2], b"D".to_vec());
        assert_eq!(result.concat[3], b"D".to_vec());
    }

    #[test]
    fn constant_zero_emits_only_trimmed_polymorphic_middle_region() {
        let rows = &[b"QFCPQRRR".as_slice(), b"QDCDQRRR"];
        let result = filter_groups(sorted_with_layout(rows, 3, 0), 1.0, 0, 0, 1).unwrap();

        assert_eq!(result.partitions, vec![(0, 2, 3)]);
        assert_eq!(result.concat[0], b"FCP".to_vec());
        assert_eq!(result.concat[1], b"DCD".to_vec());
    }

    #[test]
    fn one_polymorphic_middle_column_with_constant_three_has_length_four() {
        let rows = &[b"AAACRRR".as_slice(), b"AAADRRR"];
        let result = filter_groups(sorted_with_k(rows, 3), 1.0, 3, 0, 1).unwrap();

        assert_eq!(result.partitions, vec![(0, 3, 4)]);
        assert_eq!(result.concat[0], b"CRRR".to_vec());
        assert_eq!(result.concat[1], b"DRRR".to_vec());
    }

    #[test]
    fn divergent_row_masking_happens_before_polymorphic_middle_filtering() {
        let rows = &[b"ACDEFGK".as_slice(), b"ACDEFGK", b"APPPPPK"];
        let result = filter_groups(sorted(rows), 1.0, 0, 5, 1).unwrap();

        assert!(result.partitions.is_empty());
        assert!(result.concat.iter().all(Vec::is_empty));
    }

    #[test]
    fn mask_zero_disables_divergent_row_masking() {
        let rows = &[b"ACDEFGK".as_slice(), b"ACDEFGK", b"APPPPPK"];
        let result = filter_groups(sorted(rows), 1.0, 0, 0, 1).unwrap();

        assert_eq!(result.partitions, vec![(0, 4, 5)]);
        assert_eq!(result.concat[0], b"CDEFG".to_vec());
        assert_eq!(result.concat[1], b"CDEFG".to_vec());
        assert_eq!(result.concat[2], b"PPPPP".to_vec());
    }

    #[test]
    fn groups_of_the_same_protein_are_made_adjacent_and_numbered() {
        // Raw-candidate order: protein 7, protein 9, protein 7, then a group sharing
        // protein 7 in only one of its two species (50%, so not linked).
        let mut arena = BlockArena::new();
        let mut raw_candidates = Vec::new();
        for (key, rows, proteins) in [
            (1u64, [b"C".as_slice(), b"D"], [7u32, 7]),
            (2, [b"E".as_slice(), b"F"], [9, 9]),
            (3, [b"G".as_slice(), b"H"], [7, 7]),
            (4, [b"K".as_slice(), b"L"], [7, 8]),
        ] {
            let mut cand = candidate(&rows, &mut arena, 0);
            cand.key = (key, key);
            for (occurrence, protein_id) in cand.group.occurrences.iter_mut().zip(proteins) {
                occurrence.protein_id = protein_id;
            }
            raw_candidates.push(cand);
        }
        let mut sorted = sorted_with_layout(&[b"C", b"D"], 1, 0);
        sorted.arena = arena;
        sorted.raw_candidates = raw_candidates;
        sorted.alphabet = Alphabet::new(None);
        let result = filter_groups(sorted, 1.0, 0, 0, 2).unwrap();

        assert_eq!(result.concat[0], b"CGEK".to_vec());
        assert_eq!(result.concat[1], b"DHFL".to_vec());
        assert_eq!(
            result.partitions,
            vec![(0, 0, 1), (1, 1, 1), (2, 2, 1), (3, 3, 1)]
        );
        assert_eq!(result.partition_clusters, vec![1, 1, 2, 3]);
    }

    #[test]
    fn constant_tail_columns_failing_missingness_are_not_appended() {
        let rows = &[b"ACT".as_slice(), b"AD-", b"AC-", b"AD-"];
        let result = filter_groups(sorted_with_layout(rows, 1, 1), 0.75, 1, 0, 1).unwrap();

        assert_eq!(result.partitions, vec![(0, 0, 1)]);
        assert_eq!(result.concat[0], b"C".to_vec());
        assert_eq!(result.concat[1], b"D".to_vec());
        assert_eq!(result.concat[2], b"C".to_vec());
        assert_eq!(result.concat[3], b"D".to_vec());
    }
}
