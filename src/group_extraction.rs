//! Raw variant group extraction pipeline.
//!
//! The pipeline encodes amino-acid FASTA records into a compact selected alphabet,
//! finds `k`-mer anchors shared by enough species, extracts short variable
//! blocks between local bubble-boundary anchors, and merges raw observations across species.
use anyhow::{anyhow, bail, Result};
use hashbrown::HashMap;
use rayon::{prelude::*, ThreadPoolBuilder};
use seq_io::fasta::{Reader as FastaReader, Record};
use std::io::{self, Write};
use std::sync::Mutex;

use crate::io::{open_fasta, SpeciesInput};
use crate::kmer_counts::{KmerBuckets, KmerCounter, KmerCounts};
use crate::recode::Alphabet;
use crate::run_log::{say, RunLog};

const START_CLUSTER_SPAN: usize = 10;

struct ProteomeProgress {
    current: Mutex<usize>,
    total: usize,
}

impl ProteomeProgress {
    fn new(total: usize) -> Self {
        Self {
            current: Mutex::new(0),
            total,
        }
    }

    fn increment(&self) {
        let mut current = self.current.lock().expect("progress mutex poisoned");
        *current += 1;
        self.draw(*current);
    }

    fn draw(&self, current: usize) {
        const WIDTH: usize = 45;
        const BLUE: &str = "\x1b[34m";
        const RESET: &str = "\x1b[0m";

        let filled = current
            .saturating_mul(WIDTH)
            .checked_div(self.total)
            .unwrap_or(WIDTH);
        let empty = WIDTH.saturating_sub(filled);
        eprint!(
            "\r  {BLUE}[{}{}]{RESET} {}/{} proteome files",
            "=".repeat(filled),
            " ".repeat(empty),
            current,
            self.total
        );
        let _ = io::stderr().flush();
    }

    fn finish(&self) {
        eprintln!();
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct BlockAa {
    start: usize,
    len: u16,
}

impl BlockAa {
    #[inline]
    pub(crate) fn len(&self) -> usize {
        self.len as usize
    }
}

#[derive(Clone, Default, Debug)]
pub(crate) struct BlockArena {
    data: Vec<u8>,
}

impl BlockArena {
    pub(crate) fn new() -> Self {
        Self { data: Vec::new() }
    }

    pub(crate) fn push(&mut self, slice: &[u8]) -> Result<BlockAa> {
        let start = self.data.len();
        if slice.len() > u16::MAX as usize {
            bail!("amino-acid block length {} exceeds u16::MAX", slice.len());
        }
        self.data.extend_from_slice(slice);
        Ok(BlockAa {
            start,
            len: slice.len() as u16,
        })
    }

    #[inline]
    pub(crate) fn get(&self, block: BlockAa) -> &[u8] {
        let start = block.start;
        let end = start + block.len as usize;
        &self.data[start..end]
    }
}

/// Pair of left/right encoded anchors that brackets one candidate variable block.
pub(crate) type AnchorPair = (u64, u64);
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct BlockOccurrence {
    pub(crate) sid: u16,
    pub(crate) protein_id: u32,
    pub(crate) sequence_id: u32,
}

#[derive(Debug, Default)]
pub(crate) struct RawGroup {
    /// Unique middle + right-anchor-prefix sequences, in first-occurrence order.
    pub(crate) sequences: Vec<BlockAa>,
    /// Every occurrence in its original deterministic order.
    pub(crate) occurrences: Vec<BlockOccurrence>,
}
pub(crate) type RawDirectGroups = HashMap<AnchorPair, RawGroup>;

#[derive(Clone, Copy, Debug)]
struct LocalBlockObs {
    protein_id: u32,
    aa: BlockAa,
}
type LocalRawDirectGroups = HashMap<AnchorPair, Vec<LocalBlockObs>>;

#[derive(Clone, Copy, Debug)]
/// One rolling `k`-mer hit and the sequence interval it covers.
struct KmerHit {
    kmer: u64,
    start: usize,
    end: usize,
    /// Number of species containing the k-mer if shared, 0 otherwise.
    occupancy: u32,
    shared: bool,
}

#[derive(Clone, Copy, Debug)]
struct StartCandidate {
    hit: KmerHit,
}

fn is_better_start(candidate: StartCandidate, best: StartCandidate) -> bool {
    candidate.hit.occupancy > best.hit.occupancy
        || (candidate.hit.occupancy == best.hit.occupancy && candidate.hit.start < best.hit.start)
}

fn select_best_starts_per_local_cluster(starts: &[StartCandidate]) -> Vec<KmerHit> {
    let mut selected = Vec::new();

    if starts.is_empty() {
        return selected;
    }

    let mut cluster_start_pos = starts[0].hit.start;
    let mut best = starts[0];

    for &candidate in &starts[1..] {
        if candidate.hit.start < cluster_start_pos + START_CLUSTER_SPAN {
            if is_better_start(candidate, best) {
                best = candidate;
            }
        } else {
            selected.push(best.hit);
            cluster_start_pos = candidate.hit.start;
            best = candidate;
        }
    }

    selected.push(best.hit);
    selected
}

#[allow(clippy::too_many_arguments)]
fn extract_bubble_pairs(
    aa: &[u8],
    start_anchors: &[KmerHit],
    end_anchors: &[KmerHit],
    length_middle: usize,
    constant: usize,
    _sid: u16,
    protein_id: u32,
    groups: &mut LocalRawDirectGroups,
    arena: &mut BlockArena,
) -> Result<()> {
    let mut first_end = 0usize;

    for &left in start_anchors {
        while first_end < end_anchors.len() && end_anchors[first_end].start <= left.end {
            first_end += 1;
        }

        let mut j = first_end;
        let mut best_right: Option<KmerHit> = None;

        while j < end_anchors.len() {
            let right = end_anchors[j];

            if right.start <= left.end {
                j += 1;
                continue;
            }

            let middle_len = right.start - left.end;

            if middle_len > length_middle {
                break;
            }

            let replace = match best_right {
                None => true,
                Some(best) => {
                    right.occupancy > best.occupancy
                        || (right.occupancy == best.occupancy && right.start < best.start)
                }
            };

            if replace {
                best_right = Some(right);
            }

            j += 1;
        }

        let Some(right) = best_right else {
            continue;
        };

        groups
            .entry((left.kmer, right.kmer))
            .or_default()
            .push(LocalBlockObs {
                protein_id,
                aa: arena.push(&aa[left.end..right.start + constant])?,
            });
    }

    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn extract_from_valid_segment(
    aa: &[u8],
    encoded: &[u8],
    k: usize,
    k_mask: u64,
    bits_per_state: u32,
    counts: &KmerCounts,
    min_needed: u32,
    length_middle: usize,
    constant: usize,
    sid: u16,
    protein_id: u32,
    groups: &mut LocalRawDirectGroups,
    arena: &mut BlockArena,
) -> Result<()> {
    // This function works only on already-valid amino-acid stretches. Unknown or
    // ambiguous residues split proteins into separate valid segments upstream.
    if encoded.len() < k || k == 0 {
        return Ok(());
    }

    let mut start_candidates = Vec::new();
    let mut end_anchors = Vec::new();
    let mut previous_hit: Option<KmerHit> = None;

    // Roll a compact `k`-mer code over the segment, then look up the occupancies
    // counted by the first pass for all `k`-mers of the segment (in one call, so that
    // the memory of each lookup can be prefetched).
    let mut roll = 0u64;
    let mut kmers = Vec::with_capacity(encoded.len() + 1 - k);
    for (pos, &a) in encoded.iter().enumerate() {
        debug_assert_ne!(a, 255);
        roll = ((roll << bits_per_state) | (a as u64)) & k_mask;
        if pos + 1 >= k {
            kmers.push(roll);
        }
    }
    let occupancies = counts.occupancies(&kmers);

    // Comparisons between neighbouring `k`-mers find the bubble boundaries.
    for (start, (&kmer, &occupancy)) in kmers.iter().zip(&occupancies).enumerate() {
        let current_hit = KmerHit {
            kmer,
            start,
            end: start + k,
            occupancy,
            shared: occupancy >= min_needed,
        };

        if let Some(previous) = previous_hit {
            if previous.shared && previous.occupancy > current_hit.occupancy {
                start_candidates.push(StartCandidate { hit: previous });
            }
            if current_hit.shared && previous.occupancy < current_hit.occupancy {
                end_anchors.push(current_hit);
            }
        }

        previous_hit = Some(current_hit);
    }

    // Start candidates are shared k-mers preceding a lower-occupancy k-mer, ranked
    // by occupancy and then the left-most position within each local cluster. End
    // candidates are shared k-mers following a lower-occupancy k-mer, ranked by
    // occupancy and then the left-most position among valid right anchors. Starts
    // and ends are collected in hit order, so the extraction loop can prune by
    // position without sorting or testing every possible pair.
    let start_anchors = select_best_starts_per_local_cluster(&start_candidates);
    extract_bubble_pairs(
        aa,
        &start_anchors,
        &end_anchors,
        length_middle,
        constant,
        sid,
        protein_id,
        groups,
        arena,
    )
}

struct SpeciesExtraction {
    /// Species index used to place species-local metadata in global storage.
    sid: usize,
    /// Raw amino-acid bytes referenced by this species' block observations.
    arena: BlockArena,
    /// Raw block observations produced by this species.
    groups: LocalRawDirectGroups,
    /// Protein descriptions indexed by per-observation protein IDs.
    protein_names: Vec<String>,
}

/// Merges species extractions one at a time into the global structures.
///
/// Once `merged` species are in, a group seen in `s` of them can reach at most
/// `s + (n - merged)` species. Groups that can no longer reach `min_needed` are
/// dropped, and new groups are no longer created when too few species remain. These
/// groups would be rejected by the support filter anyway, so dropping them early
/// changes nothing but memory and time.
struct Merger {
    groups: RawDirectGroups,
    arena: BlockArena,
    protein_names: Vec<Vec<String>>,
    n: usize,
    min_needed: usize,
    merged: usize,
}

impl Merger {
    fn new(n: usize, min_needed: usize) -> Self {
        Self {
            groups: HashMap::new(),
            arena: BlockArena::new(),
            protein_names: vec![Vec::new(); n],
            n,
            min_needed,
            merged: 0,
        }
    }

    fn merge(&mut self, extraction: SpeciesExtraction) -> Result<()> {
        let sid = extraction.sid;
        self.protein_names[sid] = extraction.protein_names;
        // A group first seen now can reach at most `n - merged` species.
        let can_create = self.n - self.merged >= self.min_needed;
        for (key, observations) in extraction.groups {
            let group = if can_create {
                self.groups.entry(key).or_default()
            } else if let Some(group) = self.groups.get_mut(&key) {
                group
            } else {
                continue;
            };
            for obs in observations {
                let sequence = extraction.arena.get(obs.aa);
                let sequence_id = if let Some(id) = find_sequence_id(group, sequence, &self.arena) {
                    id
                } else {
                    let id = u32::try_from(group.sequences.len())
                        .map_err(|_| anyhow!("too many unique sequences for one anchor pair"))?;
                    group.sequences.push(self.arena.push(sequence)?);
                    id
                };
                group.occurrences.push(BlockOccurrence {
                    sid: sid as u16,
                    protein_id: obs.protein_id,
                    sequence_id,
                });
            }
        }
        self.merged += 1;

        // Drop groups about 16 times over the run, and always after the last species.
        let remaining = self.n - self.merged;
        let step = (self.n / 16).max(1);
        if remaining < self.min_needed && (self.merged.is_multiple_of(step) || remaining == 0) {
            let min_seen = self.min_needed - remaining;
            // The occurrences of a species are contiguous: each run is one species.
            self.groups.retain(|_, group| {
                let species = group.occurrences.chunk_by(|a, b| a.sid == b.sid).count();
                species >= min_seen
            });
        }
        Ok(())
    }
}

fn find_sequence_id(group: &RawGroup, sequence: &[u8], arena: &BlockArena) -> Option<u32> {
    group
        .sequences
        .iter()
        .position(|&block| arena.get(block) == sequence)
        .and_then(|id| u32::try_from(id).ok())
}

// Bound validation work per input file, independent of proteome/genome size.
const PROTEOME_CHECK_MAX_BYTES: usize = 8192;
const PROTEOME_CHECK_MIN_LETTERS: usize = 100;
const PROTEOME_CHECK_NUCLEOTIDE_PERCENT: usize = 90;

#[derive(Default)]
struct ProteomeInputCheck {
    scanned: usize,
    informative: usize,
    nucleotides: usize,
}

impl ProteomeInputCheck {
    fn observe(&mut self, seq: &[u8]) {
        for &b in seq.iter().take(PROTEOME_CHECK_MAX_BYTES - self.scanned) {
            self.scanned += 1;
            let b = b.to_ascii_uppercase();
            // N/X cannot reliably distinguish unknown DNA from protein residues.
            // Ignore formatting, gaps, and stop symbols as well.
            if !b.is_ascii_alphabetic() || matches!(b, b'N' | b'X') {
                continue;
            }
            self.informative += 1;
            self.nucleotides += matches!(b, b'A' | b'C' | b'G' | b'T' | b'U') as usize;
        }
    }

    fn validate(&self, path: &std::path::Path) -> Result<()> {
        if self.informative >= PROTEOME_CHECK_MIN_LETTERS
            && self.nucleotides * 100 >= self.informative * PROTEOME_CHECK_NUCLEOTIDE_PERCENT
        {
            bail!(
                "the file {} appears to contain nucleotide sequences rather than amino-acid sequences. Use --genomes for bacterial genome input.",
                path.display()
            );
        }
        Ok(())
    }
}

/// Pass 1: report every `k`-mer code of a proteome (duplicates included) to `add`.
fn count_species_kmers(
    input: &SpeciesInput,
    k: usize,
    k_mask: u64,
    alphabet: Alphabet,
    validate_proteome: bool,
    mut add: impl FnMut(u64),
) -> Result<()> {
    let rdr = open_fasta(&input.path)?;
    let mut r = FastaReader::new(rdr);
    let bits_per_state = alphabet.bits_per_state();
    let mut input_check = validate_proteome.then(ProteomeInputCheck::default);
    while let Some(rec) = r.next() {
        let rec = rec?;
        // One branch per FASTA record; no checks in the residue/k-mer loop.
        if let Some(check) = input_check.as_mut() {
            check.observe(rec.seq());
            if check.scanned == PROTEOME_CHECK_MAX_BYTES {
                check.validate(&input.path)?;
                input_check = None;
            }
        }
        let mut roll = 0u64;
        let mut have = 0usize;
        for &b in rec.seq() {
            if b.is_ascii_whitespace() {
                continue;
            }
            let a = alphabet.encode(b);
            if a == 255 {
                roll = 0;
                have = 0;
                continue;
            }
            roll = ((roll << bits_per_state) | (a as u64)) & k_mask;
            if have < k {
                have += 1;
            }
            if have == k {
                add(roll);
            }
        }
    }
    if let Some(check) = input_check {
        check.validate(&input.path)?;
    }
    Ok(())
}

fn normalize_protein_description(desc: &str) -> String {
    let trimmed = desc.trim();
    trimmed
        .split_once(" [")
        .map(|(name, _)| name.trim_end())
        .unwrap_or(trimmed)
        .to_string()
}

#[allow(clippy::too_many_arguments)]
fn extract_species_blocks(
    sid: usize,
    input: &SpeciesInput,
    k: usize,
    k_mask: u64,
    counts: &KmerCounts,
    min_needed: u32,
    length_middle: usize,
    constant: usize,
    alphabet: Alphabet,
) -> Result<SpeciesExtraction> {
    // Split each protein at ambiguous residues. Valid stretches are independently
    // scanned for adjacent shared-anchor runs.
    let rdr = open_fasta(&input.path)?;
    let mut r = FastaReader::new(rdr);
    let mut groups: LocalRawDirectGroups = HashMap::new();
    let mut arena = BlockArena::new();
    let mut protein_names = Vec::new();
    let min_block_len = 2 * k + 1;
    let bits_per_state = alphabet.bits_per_state();
    let mut aa_segment = Vec::new();
    let mut encoded_segment = Vec::new();
    while let Some(rec) = r.next() {
        let rec = rec?;
        let protein_desc = rec.desc().transpose()?.map(str::trim).unwrap_or_default();
        let protein_name = normalize_protein_description(protein_desc);
        let protein_id = protein_names.len();
        if protein_id > u32::MAX as usize {
            bail!(
                "too many protein records in species {} to index with u32",
                input.name
            );
        }
        protein_names.push(protein_name);
        let protein_id = protein_id as u32;
        aa_segment.clear();
        encoded_segment.clear();
        let seq_len = rec.seq().len();
        if aa_segment.capacity() < seq_len {
            aa_segment.reserve(seq_len - aa_segment.capacity());
        }
        if encoded_segment.capacity() < seq_len {
            encoded_segment.reserve(seq_len - encoded_segment.capacity());
        }
        for &b in rec.seq() {
            if b.is_ascii_whitespace() {
                continue;
            }
            let up = b.to_ascii_uppercase();
            let rv = alphabet.encode(up);
            if rv == 255 {
                if encoded_segment.len() >= min_block_len {
                    extract_from_valid_segment(
                        &aa_segment,
                        &encoded_segment,
                        k,
                        k_mask,
                        bits_per_state,
                        counts,
                        min_needed,
                        length_middle,
                        constant,
                        sid as u16,
                        protein_id,
                        &mut groups,
                        &mut arena,
                    )?;
                }
                aa_segment.clear();
                encoded_segment.clear();
            } else {
                aa_segment.push(up);
                encoded_segment.push(rv);
            }
        }
        if encoded_segment.len() >= min_block_len {
            extract_from_valid_segment(
                &aa_segment,
                &encoded_segment,
                k,
                k_mask,
                bits_per_state,
                counts,
                min_needed,
                length_middle,
                constant,
                sid as u16,
                protein_id,
                &mut groups,
                &mut arena,
            )?;
        }
    }

    Ok(SpeciesExtraction {
        sid,
        arena,
        groups,
        protein_names,
    })
}

/// Handoff from raw group extraction to post-extraction sorting and deduplication.
pub(crate) struct RawExtractedGroups {
    /// Species names in deterministic row order.
    pub(crate) species_names: Vec<String>,
    /// Stored middle amino acids and right-anchor prefixes referenced by observations.
    pub(crate) arena: BlockArena,
    /// Raw block observations grouped by original bracketing anchor pairs.
    pub(crate) groups: RawDirectGroups,
    /// Per-species protein-name tables referenced by species-local protein IDs.
    pub(crate) protein_names: Vec<Vec<String>>,
    /// Length of each complete encoded anchor in the logical full path.
    pub(crate) k: usize,
    /// Number of original right-anchor amino acids stored after each middle.
    pub(crate) constant: usize,
    /// Minimum species support threshold used during extraction.
    pub(crate) min_needed: usize,
    /// Number of species represented by `species_names`.
    pub(crate) n_species: usize,
}
#[allow(clippy::too_many_arguments)]
pub(crate) fn extract_groups(
    inputs: &[SpeciesInput],
    k: usize,
    min_freq: f32,
    length_middle: usize,
    constant: usize,
    alphabet: Alphabet,
    num_threads: usize,
    validate_proteomes: bool,
    log: &RunLog,
) -> Result<RawExtractedGroups> {
    // Stage 1: determine the occupancy threshold and build a deterministic local
    // Rayon pool instead of changing the process-global pool.
    let n = inputs.len();
    if n > u16::MAX as usize {
        bail!(
            "too many species ({n}) for compact direct block observations; maximum is {}",
            u16::MAX
        );
    }
    let min_needed = (min_freq * n.max(1) as f32).ceil() as u32;
    let k_mask = alphabet.packed_mask(k);
    let n_threads = num_threads.max(1);
    let pool = ThreadPoolBuilder::new().num_threads(n_threads).build()?;

    // Stage 2: count species occupancies exactly. Each worker collects the k-mers of a
    // proteome, then adds them to the count tables one table at a time.
    say!(log, " . pass 1: count k-mer occupancies");
    let count_progress = ProteomeProgress::new(n);
    count_progress.draw(0);
    let counter = KmerCounter::new(n, min_needed as usize);
    let count_result = pool.install(|| {
        inputs.par_iter().enumerate().try_for_each_init(
            KmerBuckets::new,
            |buckets, (sid, input)| {
                buckets.clear();
                let result =
                    count_species_kmers(input, k, k_mask, alphabet, validate_proteomes, |kmer| {
                        buckets.push(kmer)
                    });
                if result.is_ok() {
                    counter.add_species(sid as u16, buckets);
                }
                count_progress.increment();
                result
            },
        )
    });
    count_progress.finish();
    count_result?;
    let counts = counter.finish();

    // Stage 3: each worker extracts one species, then merges it into the global
    // structures under a lock, whatever the species completion order. Merging on
    // the workers keeps the number of busy threads to the number requested.
    say!(log, " . pass 2: extract sequences");
    let extraction_progress = ProteomeProgress::new(n);
    extraction_progress.draw(0);
    let merger = Mutex::new(Merger::new(n, min_needed as usize));
    let extraction_result = pool.install(|| {
        inputs.par_iter().enumerate().try_for_each(|(sid, input)| {
            let result = extract_species_blocks(
                sid,
                input,
                k,
                k_mask,
                &counts,
                min_needed,
                length_middle,
                constant,
                alphabet,
            )
            .and_then(|extraction| {
                merger
                    .lock()
                    .expect("merger mutex poisoned")
                    .merge(extraction)
            });
            extraction_progress.increment();
            result
        })
    });
    extraction_progress.finish();
    extraction_result?;
    let merger = merger.into_inner().expect("merger mutex poisoned");
    Ok(RawExtractedGroups {
        species_names: inputs.iter().map(|x| x.name.clone()).collect(),
        arena: merger.arena,
        groups: merger.groups,
        protein_names: merger.protein_names,
        k,
        constant,
        min_needed: min_needed as usize,
        n_species: n,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn proteome_check_detects_dna_and_rna_with_case_whitespace_and_unknowns() {
        for seq in [b"acgt nNX \n".repeat(100), b"acgu".repeat(100)] {
            let mut check = ProteomeInputCheck::default();
            check.observe(&seq);
            let error = check
                .validate(std::path::Path::new("example.fna"))
                .unwrap_err();
            assert!(error.to_string().contains("example.fna"));
            assert!(error.to_string().contains("--genomes"));
        }
    }

    #[test]
    fn proteome_check_threshold_and_minimum_are_exact() {
        for (dna, other, rejected) in [
            (90, 10, true),
            (89, 11, false),
            (99, 0, false),
            (100, 0, true),
        ] {
            let mut check = ProteomeInputCheck::default();
            check.observe(&vec![b'A'; dna]);
            check.observe(&vec![b'E'; other]);
            assert_eq!(
                check.validate(std::path::Path::new("input")).is_err(),
                rejected
            );
        }
        let mut check = ProteomeInputCheck::default();
        check.observe(&b"NX- *\n".repeat(2000));
        assert!(check.validate(std::path::Path::new("input")).is_ok());
    }

    #[test]
    fn proteome_check_is_bounded_and_samples_across_records() {
        let mut check = ProteomeInputCheck::default();
        check.observe(&b"ACGT".repeat(30));
        // A first low-complexity protein is not classified on its own.
        check.observe(&b"ACDEFGHIKLMNPQRSTVWY".repeat(1000));
        assert_eq!(check.scanned, PROTEOME_CHECK_MAX_BYTES);
        assert!(check.validate(std::path::Path::new("proteins")).is_ok());
        let before = (check.scanned, check.informative, check.nucleotides);
        check.observe(&b"ACGT".repeat(1000));
        assert_eq!(
            before,
            (check.scanned, check.informative, check.nucleotides)
        );
    }

    /// K-mer codes of a proteome file, as counted by pass 1.
    fn file_kmers(input: &SpeciesInput, alphabet: Alphabet, validate: bool) -> Result<Vec<u64>> {
        let mut kmers = Vec::new();
        count_species_kmers(
            input,
            8,
            alphabet.packed_mask(8),
            alphabet,
            validate,
            |kmer| kmers.push(kmer),
        )?;
        Ok(kmers)
    }

    #[test]
    fn input_validation_preserves_counting_and_can_be_disabled() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("proteins.faa");
        let data = format!(
            ">short\n{}\n>long\n{}\n>last\n{}\n",
            "ACDEFGHIKLMNPQRSTVWY".repeat(5),
            "ACDEFGHIKLMNPQRSTVWY".repeat(700),
            "WYVTSRQPNMLKIHGFEDCA".repeat(7)
        );
        std::fs::write(&path, data).unwrap();
        let input = SpeciesInput {
            name: "example".into(),
            path,
        };
        for scheme in [
            None,
            Some(crate::RecodeScheme::SR6),
            Some(crate::RecodeScheme::Dayhoff6),
            Some(crate::RecodeScheme::KGB6),
        ] {
            let alphabet = Alphabet::new(scheme);
            let checked = file_kmers(&input, alphabet, true).unwrap();
            assert_eq!(checked, file_kmers(&input, alphabet, false).unwrap());
            assert!(!checked.is_empty());
        }
        std::fs::write(&input.path, format!(">dna\n{}\n", "ACGT".repeat(3000))).unwrap();
        let alphabet = Alphabet::new(None);
        assert!(file_kmers(&input, alphabet, true).is_err());
        assert!(file_kmers(&input, alphabet, false).is_ok());
    }

    #[test]
    fn kmers_skip_line_breaks_and_do_not_span_records_or_invalid_residues() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("proteins.faa");
        // 12 + 9 valid residues around B (invalid) in a wrapped record, then 8 and 7.
        let data = ">a\nACDEFGHIK\nLMN\r\nBPQRSTVWYA\n>b\nCDEFGHIK\n>c\nLMNPQRS\n";
        std::fs::write(&path, data).unwrap();
        let input = SpeciesInput {
            name: "example".into(),
            path,
        };
        let alphabet = Alphabet::new(None);
        let kmers = file_kmers(&input, alphabet, false).unwrap();
        assert_eq!(kmers.len(), 5 + 2 + 1);
        let pack = |aa: &[u8]| {
            aa.iter()
                .fold(0u64, |code, &b| (code << 5) | alphabet.encode(b) as u64)
        };
        assert_eq!(kmers[0], pack(b"ACDEFGHI"));
        assert_eq!(kmers[4], pack(b"FGHIKLMN"));
        assert_eq!(kmers[5], pack(b"PQRSTVWY"));
        assert_eq!(kmers[7], pack(b"CDEFGHIK"));
    }

    #[test]
    fn below_threshold_counts_do_not_change_anchor_boundaries() {
        // Pass 2 reads the counts of k-mers below the threshold as 0.
        for threshold in 1..=32 {
            for left in 0..=32 {
                for right in 0..=32 {
                    let boundaries = |a, b| (a >= threshold && a > b, b >= threshold && a < b);
                    let read = |count| if count < threshold { 0 } else { count };
                    assert_eq!(boundaries(left, right), boundaries(read(left), read(right)));
                }
            }
        }
    }

    #[test]
    fn normalize_protein_description_removes_organism_suffix() {
        assert_eq!(
            normalize_protein_description("hypothetical protein [Escherichia coli]"),
            "hypothetical protein"
        );
        assert_eq!(
            normalize_protein_description("hypothetical protein"),
            "hypothetical protein"
        );
        assert_eq!(normalize_protein_description(""), "");
    }

    #[test]
    fn block_arena_push_and_get_preserve_exact_bytes() {
        let mut arena = BlockArena::new();
        let first = arena.push(b"ACD").unwrap();
        let second = arena.push(b"EFGH").unwrap();

        assert_eq!(first.len(), 3);
        assert_eq!(second.len(), 4);
        assert_eq!(arena.get(first), b"ACD");
        assert_eq!(arena.get(second), b"EFGH");
    }

    #[test]
    fn bubble_extraction_stores_middle_and_only_requested_right_prefix() {
        let aa = b"AAABBCCCD";
        let left = KmerHit {
            kmer: 1,
            start: 0,
            end: 3,
            occupancy: 2,
            shared: true,
        };
        let right = KmerHit {
            kmer: 2,
            start: 5,
            end: 8,
            occupancy: 2,
            shared: true,
        };
        for (constant, expected) in [(2, b"BBCC".as_slice()), (0, b"BB".as_slice())] {
            let mut groups = LocalRawDirectGroups::new();
            let mut arena = BlockArena::new();
            extract_bubble_pairs(
                aa,
                &[left],
                &[right],
                10,
                constant,
                0,
                0,
                &mut groups,
                &mut arena,
            )
            .unwrap();
            assert_eq!(arena.get(groups[&(1, 2)][0].aa), expected);
        }
    }

    fn extraction(sid: usize, protein: &str, key: AnchorPair, aa: &[u8]) -> SpeciesExtraction {
        let mut arena = BlockArena::new();
        let block = arena.push(aa).unwrap();
        let mut groups = LocalRawDirectGroups::new();
        groups.insert(
            key,
            vec![LocalBlockObs {
                protein_id: 0,
                aa: block,
            }],
        );
        SpeciesExtraction {
            sid,
            arena,
            groups,
            protein_names: vec![protein.to_string()],
        }
    }

    fn extraction_many(sid: usize, key: AnchorPair, rows: &[(&str, &[u8])]) -> SpeciesExtraction {
        let mut arena = BlockArena::new();
        let observations = rows
            .iter()
            .enumerate()
            .map(|(protein_id, &(_, aa))| LocalBlockObs {
                protein_id: protein_id as u32,
                aa: arena.push(aa).unwrap(),
            })
            .collect();
        SpeciesExtraction {
            sid,
            arena,
            groups: [(key, observations)].into_iter().collect(),
            protein_names: rows.iter().map(|(name, _)| (*name).to_string()).collect(),
        }
    }

    #[test]
    fn merge_interns_exact_sequences_and_keeps_species_local_protein_ids() {
        let key = (3, 5);
        let mut merger = Merger::new(3, 1);
        for extraction in [
            extraction_many(0, key, &[("p0", b"ABC"), ("p1", b"ABC")]),
            extraction_many(1, key, &[("p2", b"ABD")]),
            extraction_many(2, key, &[("p3", b"ABC")]),
        ] {
            merger.merge(extraction).unwrap();
        }
        let (groups, arena, names) = (merger.groups, merger.arena, merger.protein_names);
        let group = &groups[&key];
        assert_eq!(group.sequences.len(), 2);
        assert_eq!(group.occurrences.len(), 4);
        assert_eq!(
            group
                .occurrences
                .iter()
                .map(|o| o.sequence_id)
                .collect::<Vec<_>>(),
            vec![0, 0, 1, 0]
        );
        assert_eq!(
            group
                .occurrences
                .iter()
                .map(|o| o.protein_id)
                .collect::<Vec<_>>(),
            vec![0, 1, 0, 0]
        );
        assert_eq!(names[0], ["p0", "p1"]);
        assert_eq!(names[1], ["p2"]);
        assert_eq!(names[2], ["p3"]);
        assert_eq!(arena.data.len(), 6);
        assert_eq!(arena.get(group.sequences[0]), b"ABC");
        assert_eq!(arena.get(group.sequences[1]), b"ABD");
    }

    #[test]
    fn merge_drops_groups_that_cannot_reach_the_threshold() {
        // 4 species, groups need 3 of them.
        let (core, early, late) = ((1, 1), (2, 2), (3, 3));
        // One species with the given number of occurrences of each group.
        let species = |sid: usize, copies: &[(AnchorPair, usize)]| {
            let mut extraction = extraction(sid, "protein", core, b"ACDE");
            let observation = extraction.groups[&core][0];
            extraction.groups = copies
                .iter()
                .map(|&(key, n)| (key, vec![observation; n]))
                .collect();
            extraction
        };
        let mut merger = Merger::new(4, 3);
        merger.merge(species(0, &[(core, 1), (early, 2)])).unwrap();
        merger.merge(species(1, &[(core, 1)])).unwrap();
        // 2 species left: `early` (1 species) can still reach 3.
        assert!(merger.groups.contains_key(&early));
        merger.merge(species(2, &[(core, 1), (late, 1)])).unwrap();
        // 1 species left: `early` (two occurrences, but in one species) can reach 2 at
        // most, and it was too late to create `late`.
        assert!(merger.groups.contains_key(&core));
        assert!(!merger.groups.contains_key(&early));
        assert!(!merger.groups.contains_key(&late));
        merger.merge(species(3, &[(core, 1), (late, 1)])).unwrap();
        assert_eq!(merger.groups.len(), 1);
        assert_eq!(merger.groups[&core].occurrences.len(), 4);
    }

    #[test]
    fn repeated_occurrences_store_one_block_per_distinct_sequence() {
        let key = (7, 9);
        let variants: [&[u8]; 4] = [
            b"ABCDEFGHIJKLMNOPQRST",
            b"ABCDEFGHIJKLMNOPQRSU",
            b"ABCDEFGHIJKLMNOPQRSV",
            b"ABCDEFGHIJKLMNOPQRSW",
        ];
        let rows: Vec<(&str, &[u8])> = (0..100)
            .map(|i| ("protein", variants[i % variants.len()]))
            .collect();
        let extraction = extraction_many(0, key, &rows);
        let mut merger = Merger::new(1, 1);
        merger.merge(extraction).unwrap();
        let (groups, arena) = (merger.groups, merger.arena);
        assert_eq!(groups[&key].sequences.len(), 4);
        assert_eq!(groups[&key].occurrences.len(), 100);
        assert_eq!(arena.data.len(), 80);
    }

    #[test]
    fn one_hundred_identical_occurrences_store_one_sequence_copy() {
        let key = (11, 13);
        let rows = vec![("protein", b"ABCDEFGHIJKLMNOPQRST".as_slice()); 100];
        let extraction = extraction_many(0, key, &rows);
        let mut merger = Merger::new(1, 1);
        merger.merge(extraction).unwrap();
        let (groups, arena) = (merger.groups, merger.arena);
        assert_eq!(groups[&key].sequences.len(), 1);
        assert_eq!(groups[&key].occurrences.len(), 100);
        assert_eq!(arena.data.len(), 20);
    }

    #[test]
    fn species_merge_order_preserves_effective_raw_data() {
        let key = (7, 11);
        let merge = |order: &[usize]| {
            let mut merger = Merger::new(3, 1);
            for &sid in order {
                let (name, aa): (&str, &[u8]) = match sid {
                    0 => ("protein_0", b"AAAA"),
                    1 => ("protein_1", b"BBBB"),
                    2 => ("protein_2", b"CCCC"),
                    _ => unreachable!(),
                };
                merger.merge(extraction(sid, name, key, aa)).unwrap();
            }
            let (groups, arena, protein_names) =
                (merger.groups, merger.arena, merger.protein_names);
            let group = groups.get(&key).unwrap();
            let mut effective: Vec<_> = group
                .occurrences
                .iter()
                .map(|obs| {
                    (
                        obs.sid,
                        obs.protein_id,
                        protein_names[obs.sid as usize][obs.protein_id as usize].clone(),
                        arena
                            .get(group.sequences[obs.sequence_id as usize])
                            .to_vec(),
                    )
                })
                .collect();
            effective.sort();
            (protein_names, effective)
        };

        assert_eq!(merge(&[0, 1, 2]), merge(&[2, 0, 1]));
    }
}
