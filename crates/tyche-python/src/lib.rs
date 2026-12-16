//! Thin Python boundary for Tyche. All statistical methods run in Rust.
use pyo3::{exceptions::PyValueError, prelude::*};
use tyche_core::statistics::{SelectionSample, SortedSample, UnitProbability, sample_shape};
use tyche_core::{
    Bootstrap, CheckedMoments, ConformalCalibrator, Covariance, PopulationVariance, SampleVariance,
    Seed,
};

fn invalid(error: impl std::fmt::Display) -> PyErr {
    PyValueError::new_err(error.to_string())
}

/// Return mean, variance and standard deviation. Sample correction defaults to one.
#[pyfunction]
#[pyo3(signature=(values, *, ddof=1))]
fn moments(py: Python<'_>, values: Vec<f64>, ddof: usize) -> PyResult<(f64, f64, f64)> {
    py.detach(move || {
        let mut state = CheckedMoments::new();
        for value in values {
            state.update(value).map_err(invalid)?;
        }
        let (variance, sd) = match ddof {
            0 => (
                state.variance::<PopulationVariance>(),
                state.standard_deviation::<PopulationVariance>(),
            ),
            1 => (
                state.variance::<SampleVariance>(),
                state.standard_deviation::<SampleVariance>(),
            ),
            _ => return Err(invalid("ddof must be 0 or 1")),
        };
        Ok((
            state.mean().map_err(invalid)?,
            variance.map_err(invalid)?,
            sd.map_err(invalid)?,
        ))
    })
}

/// Type-7 linear quantile with binary64-rounded rank.
#[pyfunction]
fn quantile(py: Python<'_>, mut values: Vec<f64>, probability: f64) -> PyResult<f64> {
    py.detach(move || {
        let p = UnitProbability::new(probability).map_err(invalid)?;
        Ok(SelectionSample::new(&mut values)
            .map_err(invalid)?
            .linear_quantile(p))
    })
}

/// Median, unscaled median absolute deviation and empirical IQR.
#[pyfunction]
fn robust_summary(py: Python<'_>, mut values: Vec<f64>) -> PyResult<(f64, f64, f64)> {
    py.detach(move || {
        values.sort_unstable_by(f64::total_cmp);
        let s = SortedSample::new(&values).map_err(invalid)?;
        Ok((
            s.median(),
            s.median_absolute_deviation().map_err(invalid)?,
            s.empirical_iqr().map_err(invalid)?,
        ))
    })
}

/// Population skewness and excess kurtosis.
#[pyfunction]
fn shape(py: Python<'_>, values: Vec<f64>) -> PyResult<(f64, f64)> {
    py.detach(move || {
        let s = sample_shape(&values).map_err(invalid)?;
        Ok((s.skewness(), s.excess_kurtosis()))
    })
}

/// Signed Pearson correlation of paired observations.
#[pyfunction]
fn pearson(py: Python<'_>, x: Vec<f64>, y: Vec<f64>) -> PyResult<f64> {
    py.detach(move || {
        if x.len() != y.len() {
            return Err(invalid("paired inputs must have equal length"));
        }
        let mut c = Covariance::<f64, 2>::new();
        for (a, b) in x.into_iter().zip(y) {
            c.update(&[a, b]).map_err(invalid)?;
        }
        c.pearson(0, 1).map_err(invalid)
    })
}

/// Split-conformal radius, including infinity when a finite bound is unavailable.
#[pyfunction]
fn conformal_radius(py: Python<'_>, mut scores: Vec<f64>, alpha: f64) -> PyResult<f64> {
    py.detach(move || {
        ConformalCalibrator::new(alpha)
            .map_err(invalid)?
            .calibrate_in_place(&mut scores)
            .map_err(invalid)
    })
}

/// Draw one deterministic resample of the input length.
#[pyfunction]
#[pyo3(signature=(population, *, seed, replicate=0))]
fn bootstrap_indices(
    py: Python<'_>,
    population: usize,
    seed: u64,
    replicate: u64,
) -> PyResult<Vec<usize>> {
    py.detach(move || {
        let design =
            Bootstrap::<tyche_core::SplitMix64>::new(population, population).map_err(invalid)?;
        let mut out = Vec::new();
        out.try_reserve_exact(population)
            .map_err(|_| pyo3::exceptions::PyMemoryError::new_err("resample too large"))?;
        out.resize(population, 0);
        design
            .fill_into(Seed::new(seed), replicate, &mut out)
            .map_err(invalid)?;
        Ok(out)
    })
}

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_function(wrap_pyfunction!(moments, m)?)?;
    m.add_function(wrap_pyfunction!(quantile, m)?)?;
    m.add_function(wrap_pyfunction!(robust_summary, m)?)?;
    m.add_function(wrap_pyfunction!(shape, m)?)?;
    m.add_function(wrap_pyfunction!(pearson, m)?)?;
    m.add_function(wrap_pyfunction!(conformal_radius, m)?)?;
    m.add_function(wrap_pyfunction!(bootstrap_indices, m)?)?;
    Ok(())
}
