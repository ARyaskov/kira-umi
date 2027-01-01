use kira_umi::consensus::{ConsensusOptions, SimplexConsensus};

#[test]
fn simplex_matches_direct_probability_oracle_at_multiple_depths_and_qualities() {
    let options = ConsensusOptions {
        min_reads: 1,
        min_depth: 1,
        max_quality: 93,
        ..ConsensusOptions::default()
    };
    for observations in [
        vec![(b'A', 2)],
        vec![(b'A', 20), (b'A', 20)],
        vec![(b'A', 35), (b'C', 12), (b'C', 12), (b'T', 10)],
        vec![(b'A', 10), (b'C', 10)],
        vec![(b'A', 40); 20],
    ] {
        let mut caller = SimplexConsensus::new(options).unwrap();
        for &(base, quality) in &observations {
            caller.observe(&[base], &[quality]).unwrap();
        }
        let call = caller.call().unwrap();
        let mut likelihoods = b"ACGT".map(|hypothesis| {
            let probability = observations
                .iter()
                .map(|&(base, quality)| {
                    let error = 10f64.powf(-f64::from(quality) / 10.0);
                    if base == hypothesis {
                        1.0 - error
                    } else {
                        error / 3.0
                    }
                })
                .product::<f64>();
            (hypothesis, probability)
        });
        likelihoods.sort_by(|a, b| b.1.total_cmp(&a.1));
        assert_eq!(call.depth, [observations.len() as u64]);
        if likelihoods[0].1 == likelihoods[1].1 {
            assert_eq!(call.bases, [b'N']);
            assert_eq!(call.qualities, [0]);
        } else {
            let total = likelihoods.iter().map(|outcome| outcome.1).sum::<f64>();
            let err = likelihoods[1..]
                .iter()
                .map(|outcome| outcome.1)
                .sum::<f64>()
                / total;
            let quality = (-10.0 * err.log10()).round().min(93.0) as u8;
            assert_eq!(call.bases, [likelihoods[0].0]);
            assert_eq!(call.qualities, [quality]);
        }
    }
}

#[test]
fn shared_pre_umi_error_caps_deep_families_and_post_umi_error_changes_likelihoods() {
    let options = ConsensusOptions {
        min_reads: 1,
        min_depth: 1,
        max_quality: 93,
        ..ConsensusOptions::default()
    };
    let mut simplex = SimplexConsensus::with_error_rates(options, Some(45), Some(40)).unwrap();
    for _ in 0..100 {
        simplex.observe(b"A", &[30]).unwrap();
    }
    let read = simplex.call().unwrap();
    assert_eq!(read.bases, b"A");
    assert_eq!(read.qualities, [45]);
    let mut noisy = SimplexConsensus::with_error_rates(options, None, Some(2)).unwrap();
    noisy.observe(b"A", &[40]).unwrap();
    assert_eq!(noisy.call().unwrap().qualities, [2]);
}
