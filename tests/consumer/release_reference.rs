use core::convert::Infallible;
use core::num::{NonZeroU64, NonZeroUsize};
use tyche_core::statistics::information::shannon_entropy;
use tyche_core::{
    Bootstrap, BootstrapIntervalPolicy, CheckedMean, CheckedMoments, Covariance, CovarianceError,
    MovingBlockBootstrap, SampleVariance, Seed, SplitMix64, StratifiedBootstrap,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    assert_eq!(SplitMix64::VERSION.get(), 2);
    type Normal = tyche_core::StandardNormal<f64, SplitMix64>;
    let seed = Seed::new(42);
    let mut pairs = [[0.0; 2]; 5];
    Normal::pair_stream(seed, 7, 11).fill_slice(&mut pairs)?;
    let mut values = [0.0; 5];
    let mut fast = Normal::ziggurat_stream(seed, 7, 11);
    for chunk in values.chunks_mut(3) {
        fast.fill_slice(chunk)?;
    }
    for (i, pair) in pairs.iter().enumerate() {
        let index = 7 + i as u64;
        assert_eq!(pair[0].to_bits(), Normal::at(seed, index, 11).to_bits());
        assert_eq!(
            values[i].to_bits(),
            Normal::ziggurat_at(seed, index, 11).to_bits()
        );
    }
    let entropy = shannon_entropy(&[0.5, 0.25, 0.0, 0.25], 1.0);
    assert!((entropy - 1.5 * core::f64::consts::LN_2).abs() < 1e-12);
    let mut mean = CheckedMean::<f64>::new();
    mean.update(0.0)?;
    mean.update(2.0_f64.powi(600))?;
    assert_eq!(mean.mean()?.to_bits(), 2.0_f64.powi(599).to_bits());
    let mut stats = Covariance::<f64, 2>::new();
    for row in [[1.0, 5.0], [1.0, 5.0], [1.0, 5.0], [5.0, -3.0]] {
        stats.update(&row)?;
    }
    assert_eq!(
        stats
            .covariance::<SampleVariance>()?
            .map(|r| r.map(f64::to_bits)),
        [[4.0_f64, -8.0], [-8.0, 16.0]].map(|r| r.map(f64::to_bits))
    );
    let policy = BootstrapIntervalPolicy::new(1, NonZeroU64::new(4).expect("positive"))?;
    let values = [0.0_f64, 1.0, 1.0, 2.0];
    let percentile = policy.percentile(&values)?;
    let basic = policy.basic(1.0, &values)?;
    assert_eq!(
        [percentile.lower(), percentile.upper()].map(f64::to_bits),
        [0.0_f64, 1.0].map(f64::to_bits)
    );
    assert_eq!(
        [basic.lower(), basic.upper()].map(f64::to_bits),
        [1.0_f64, 2.0].map(f64::to_bits)
    );
    iid_mean_error()?;
    dependence_and_bca();
    println!(
        "Core release consumer: moments, covariance, IID mean error, paired replay, block, strata and BCa passed"
    );
    Ok(())
}

fn iid_mean_error() -> Result<(), CovarianceError> {
    // Independent shifted oracle: [2, 2, 2, 10], mean 4, M2=48,
    // sample variance 16, standard deviation 4, standard error 2.
    let mut moments = CheckedMoments::<f64>::new();
    assert!(matches!(
        moments.iid_mean_standard_error(),
        Err(CovarianceError::InsufficientSamples(_))
    ));
    moments.update(2.0)?;
    assert!(matches!(
        moments.iid_mean_standard_error(),
        Err(CovarianceError::InsufficientSamples(_))
    ));
    moments.update_frequency(2.0, NonZeroU64::new(2).expect("positive"))?;
    assert_eq!(
        moments.iid_mean_standard_error()?.to_bits(),
        0.0_f64.to_bits()
    );
    let mut tail = CheckedMoments::<f64>::new();
    tail.update(10.0)?;
    moments.merge(tail)?;
    assert_eq!(moments.count(), 4);
    assert_eq!(moments.mean()?.to_bits(), 4.0_f64.to_bits());
    assert_eq!(moments.centered_sum().to_bits(), 48.0_f64.to_bits());
    assert_eq!(
        moments.standard_deviation::<SampleVariance>()?.to_bits(),
        4.0_f64.to_bits()
    );
    assert_eq!(
        moments.iid_mean_standard_error()?.to_bits(),
        2.0_f64.to_bits()
    );
    Ok(())
}

fn dependence_and_bca() {
    let seed = Seed::new(17);
    // Independent integer Mix13/multiply-high vectors, frozen in the
    // reference suite. Preserve whole paired rows and replicate ordering.
    let design = Bootstrap::<SplitMix64>::new(4, 3).expect("valid");
    let rows = [(1.0_f64, 10.0_f64), (2.0, 20.0), (3.0, 30.0), (4.0, 40.0)];
    let mut scratch = [0; 3];
    let mut output = [0.0_f64; 3];
    design
        .evaluate_into(
            seed,
            0,
            &rows,
            &mut scratch,
            &mut output,
            |rows, indices| {
                Ok::<f64, Infallible>(indices.iter().map(|&i| rows[i].0 + rows[i].1).sum())
            },
        )
        .expect("valid paired evaluation");
    assert_eq!(
        output.map(f64::to_bits),
        [77.0_f64, 88.0, 99.0].map(f64::to_bits)
    );
    let block = MovingBlockBootstrap::<SplitMix64>::new(5, 2, 3).expect("valid");
    let sizes = [2, 3, 1].map(|n| NonZeroUsize::new(n).expect("positive"));
    let strata = StratifiedBootstrap::<SplitMix64>::new(&sizes).expect("valid");
    let mut indices = [usize::MAX; 6];
    block.fill_into(seed, 2, &mut indices).expect("valid block");
    assert_eq!(indices, [3, 4, 3, 4, 0, 1]);
    strata
        .fill_into(seed, u64::MAX, &mut indices)
        .expect("valid strata");
    assert_eq!(indices, [0, 0, 4, 3, 2, 5]);

    // Enumerate all 4^4 ordered bootstrap resamples. Independent SciPy
    // normal adjustment fixes the one-based type-1 ranks at 14 and 254.
    let data = [1.0_f64, 2.0, 4.0, 8.0];
    let mut reps: [f64; 256] = core::array::from_fn(|i| {
        (data[i / 64] + data[i / 16 % 4] + data[i / 4 % 4] + data[i % 4]) * 0.25
    });
    reps.sort_unstable_by(f64::total_cmp);
    assert_eq!(reps[13].to_bits(), 1.75_f64.to_bits());
    assert_eq!(reps[253].to_bits(), 7.0_f64.to_bits());
    let policy = BootstrapIntervalPolicy::new(1, NonZeroU64::new(40).expect("positive"))
        .expect("valid tail");
    let jackknife = [14.0 / 3.0, 13.0 / 3.0, 11.0 / 3.0, 7.0 / 3.0];
    let result = policy.bca(3.75, &reps, &jackknife).expect("defined BCa");
    assert_eq!(result.interval().lower().to_bits(), reps[13].to_bits());
    assert_eq!(result.interval().upper().to_bits(), reps[253].to_bits());
    assert!(policy.bca(3.75, &reps, &[1.0; 4]).is_err());
}
