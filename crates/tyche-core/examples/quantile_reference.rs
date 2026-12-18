//! Public-API consumer of Tyche with independent reference data, with independent data.
use core::num::NonZeroU64;
use eunomia::{F32, F64, RealField};
use std::io::{BufWriter, Write};
use tyche_core::statistics::{
    EmpiricalProbability, SelectionSample, SortedSample, UnitProbability,
};

fn probability(n: &str, d: &str) -> EmpiricalProbability {
    EmpiricalProbability::new(
        n.parse().expect("validated reference fixture"),
        NonZeroU64::new(d.parse().expect("validated reference fixture"))
            .expect("validated reference fixture"),
    )
    .expect("validated reference fixture")
}

fn sorted<T: RealField>(values: &[f64]) -> Vec<T> {
    let mut result: Vec<T> = values.iter().copied().map(T::from_f64).collect();
    result.sort_by(|a, b| a.partial_cmp(b).expect("validated reference fixture"));
    result
}

fn ordinary<T: RealField>(path: &str, scalar: &str) -> (usize, usize) {
    let input = std::fs::read_to_string(path).expect("validated reference fixture");
    let mut comparisons = 0;
    let mut batch_comparisons = 0;
    for (line_no, line) in input.lines().enumerate().skip(1) {
        let cols: Vec<_> = line.split('\t').collect();
        let values: Vec<f64> = cols[1]
            .split(',')
            .map(|s| s.parse().expect("validated reference fixture"))
            .collect();
        let values = sorted::<T>(&values);
        let p = probability(cols[2], cols[3]);
        let expected: Vec<T> = cols[4..7]
            .iter()
            .map(|s| T::from_f64(s.parse().expect("validated reference fixture")))
            .collect();
        let sample = SortedSample::new(&values).expect("validated reference fixture");
        let mut unsorted = values.clone();
        unsorted.reverse();
        let rotate = unsorted.len() / 3;
        unsorted.rotate_left(rotate);
        let mut selected =
            SelectionSample::new(&mut unsorted).expect("validated reference fixture");
        let actual = [
            sample.empirical_quantile(p),
            sample.floor_rank_quantile(p),
            sample.linear_quantile_with(p),
            selected.empirical_quantile(p),
            selected.floor_rank_quantile(p),
            selected.linear_quantile_with(p),
            sample.linear_quantile_with(
                UnitProbability::new(
                    cols[2].parse::<f64>().expect("validated reference fixture")
                        / cols[3].parse::<f64>().expect("validated reference fixture"),
                )
                .expect("validated reference fixture"),
            ),
            selected.linear_quantile_with(
                UnitProbability::new(
                    cols[2].parse::<f64>().expect("validated reference fixture")
                        / cols[3].parse::<f64>().expect("validated reference fixture"),
                )
                .expect("validated reference fixture"),
            ),
        ];
        for (i, &value) in actual.iter().enumerate() {
            let reference = expected[if i >= 6 { 2 } else { i % 3 }];
            assert_eq!(
                value, reference,
                "ordinary {scalar} line {line_no}, method {i}"
            );
            comparisons += 1;
        }
        let q = [
            probability("1", "4"),
            probability("1", "2"),
            probability("3", "4"),
        ];
        let actual_batch = selected.floor_rank_quantiles(q);
        for (actual, p) in actual_batch.into_iter().zip(q) {
            assert_eq!(actual, sample.floor_rank_quantile(p));
            batch_comparisons += 1;
        }
    }
    (comparisons, batch_comparisons)
}

fn from_bits(s: &str, width: u32) -> f64 {
    let bits = u64::from_str_radix(s, 16).expect("validated reference fixture");
    if width == 32 {
        f64::from(f32::from_bits(u32::try_from(bits).expect("binary32 bits")))
    } else {
        f64::from_bits(bits)
    }
}

fn bits<T: RealField>(value: T, width: u32) -> String {
    if width == 32 {
        format!("{:08x}", value.to_f32().to_bits())
    } else {
        format!("{:016x}", value.to_f64().to_bits())
    }
}

fn bit_case<T: RealField>(cols: &[&str], scalar: &str, floating: bool, out: &mut impl Write) {
    let width: u32 = cols[1].parse().expect("validated reference fixture");
    let values: Vec<_> = cols[2].split(',').map(|s| from_bits(s, width)).collect();
    let values = sorted::<T>(&values);
    let sample = SortedSample::new(&values).expect("validated reference fixture");
    if floating {
        let p = UnitProbability::new(from_bits(cols[3], 64)).expect("validated reference fixture");
        let actual = sample.linear_quantile_with(p);
        writeln!(
            out,
            "floating\t{}\t{}\t{}\tsorted_linear\t{}\t{}",
            cols[0],
            width,
            scalar,
            cols[4],
            bits(actual, width)
        )
        .expect("validated reference fixture");
        let mut unsorted = values.clone();
        unsorted.reverse();
        let actual = SelectionSample::new(&mut unsorted)
            .expect("finite reference")
            .linear_quantile_with(p);
        writeln!(
            out,
            "floating\t{}\t{}\t{}\tselected_linear\t{}\t{}",
            cols[0],
            width,
            scalar,
            cols[4],
            bits(actual, width)
        )
        .expect("validated reference fixture");
    } else {
        let p = probability(cols[3], cols[4]);
        let mut unsorted = values.clone();
        unsorted.reverse();
        let mut selected =
            SelectionSample::new(&mut unsorted).expect("validated reference fixture");
        let actual = [
            sample.empirical_quantile(p),
            sample.floor_rank_quantile(p),
            sample.linear_quantile_with(p),
            selected.empirical_quantile(p),
            selected.floor_rank_quantile(p),
            selected.linear_quantile_with(p),
        ];
        for (i, value) in actual.into_iter().enumerate() {
            let method = [
                "sorted_type1",
                "sorted_floor",
                "sorted_linear",
                "selected_type1",
                "selected_floor",
                "selected_linear",
            ][i];
            writeln!(
                out,
                "rational\t{}\t{}\t{}\t{}\t{}\t{}",
                cols[0],
                width,
                scalar,
                method,
                cols[5 + i % 3],
                bits(value, width)
            )
            .expect("validated reference fixture");
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert_eq!(
        args.len(),
        3,
        "usage: consumer reference-directory output.tsv"
    );
    let root = &args[1];
    let ordinary_path = format!("{root}/quantile_reference_fixtures.tsv");
    let counts = [
        ordinary::<f32>(&ordinary_path, "f32"),
        ordinary::<f64>(&ordinary_path, "f64"),
        ordinary::<F32>(&ordinary_path, "F32"),
        ordinary::<F64>(&ordinary_path, "F64"),
    ];
    let comparisons: usize = counts.iter().map(|count| count.0).sum();
    let batch_comparisons: usize = counts.iter().map(|count| count.1).sum();
    let mut out =
        BufWriter::new(std::fs::File::create(&args[2]).expect("validated reference fixture"));
    writeln!(
        out,
        "family\tcase\twidth\tscalar\tmethod\texpected_bits\tactual_bits"
    )
    .expect("validated reference fixture");
    for (name, floating) in [
        ("rational_bit_fixtures.tsv", false),
        ("floating_bit_fixtures.tsv", true),
    ] {
        let input =
            std::fs::read_to_string(format!("{root}/{name}")).expect("validated reference fixture");
        for line in input.lines().skip(1) {
            let cols: Vec<_> = line.split('\t').collect();
            if cols[1] == "32" {
                bit_case::<f32>(&cols, "f32", floating, &mut out);
                bit_case::<F32>(&cols, "F32", floating, &mut out);
            } else {
                bit_case::<f64>(&cols, "f64", floating, &mut out);
                bit_case::<F64>(&cols, "F64", floating, &mut out);
            }
        }
    }
    out.flush().expect("validated reference fixture");
    println!(
        "ordinary_external_reference_comparisons={comparisons}; all passed for f32/f64/F32/F64"
    );
    println!(
        "also compared {batch_comparisons} batched quartile results against their sorted counterparts; not counted as independent references"
    );
    println!("bit_results={}", args[2]);
}
