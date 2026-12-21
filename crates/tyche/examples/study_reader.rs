//! Independent study reader: recover a persisted study, check it against the
//! recorded design and model, and reject inconsistent archives.
//!
//! The writer persists a Latin hypercube thermal-expansion study with its
//! complete TYCHMETA metadata (provenance, model covariance, uniform design
//! marginals and one Aequitas coordinate per column) to a filesystem store.
//! A separate store handle then reads it back as an independent consumer
//! would: it validates the physical schema before any numeric payload is
//! requested, regenerates every design point from the recorded seed and
//! stream, re-evaluates the model and requires bit-identical values. Finally
//! it shows that a different provider revision, a reordered schema, a short
//! byte budget, a corrupted payload and a missing payload are all refused.

use aequitas::systems::si::{dimensions, units};
use consus_zarr::FsStore;
use core::num::{NonZeroU32, NonZeroU64};
use std::{
    fs,
    path::Path,
    time::{SystemTime, UNIX_EPOCH},
};
use tyche::{
    ArtifactKey, ConsusArchive, CoordinateDescriptor, LatinHypercube, Parameter, ParameterSpace,
    Seed, SplitMix64, Study, StudyArchiveError, StudyCoordinates, StudyCovariance,
    StudyCovarianceKind, StudyHeader, StudyMarginal, StudyMarginals, StudyMetadataError,
    StudyPayload, StudyProvenance, StudyStatisticsSections,
};

/// Git commit of the registry Aequitas 0.12.0 package that defines the
/// descriptors below (recorded in that package's `.cargo_vcs_info.json`).
const AEQUITAS_REVISION: [u8; 20] = [
    0x23, 0xa0, 0x50, 0xd6, 0xf4, 0xfe, 0x42, 0x09, 0x36, 0x14, 0x18, 0xc1, 0x16, 0xc1, 0xfd, 0x60,
    0x1f, 0x74, 0x6e, 0x7a,
];
/// Git commit of the registry Aequitas 0.8.0 package: same descriptor wire
/// format, but a different provider identity.
const AEQUITAS_0_8_REVISION: [u8; 20] = [
    0xcf, 0xfa, 0x7e, 0x7d, 0x53, 0xf3, 0x1d, 0x62, 0x93, 0x94, 0x6c, 0xed, 0x8e, 0x21, 0x1c, 0x99,
    0xcd, 0xf3, 0x8d, 0xfd,
];
const INPUTS: [CoordinateDescriptor; 2] = [
    CoordinateDescriptor::affine::<dimensions::ThermodynamicTemperature, units::Celsius>(),
    CoordinateDescriptor::linear::<dimensions::Length, units::Millimeter>(),
];
const RESPONSES: [CoordinateDescriptor; 1] = [CoordinateDescriptor::linear::<
    dimensions::Length,
    units::Millimeter,
>()];
const SCHEMA: StudyCoordinates<'static> = StudyCoordinates {
    provider_revision: AEQUITAS_REVISION,
    inputs: &INPUTS,
    responses: &RESPONSES,
};

const SEED: u64 = 0x5459_4348_4552_4541;
const ROWS: u32 = 256;
const TEMPERATURE: (f64, f64) = (20.0, 80.0);
const LENGTH: (f64, f64) = (100.0, 200.0);
/// Linear expansion coefficient of the model, per kelvin.
const ALPHA: f64 = 1.2e-5;

fn study(
    seed: Seed,
    rows: NonZeroU32,
) -> Result<Study<'static, f64, LatinHypercube<2, SplitMix64>, 2>, Box<dyn std::error::Error>> {
    let space = ParameterSpace::new([
        Parameter::borrowed("temperature", TEMPERATURE.0, TEMPERATURE.1)?,
        Parameter::borrowed("length", LENGTH.0, LENGTH.1)?,
    ])?;
    Ok(Study::borrowed(
        "rod expansion",
        space,
        LatinHypercube::new(seed, rows),
    )?)
}

/// Elongation in millimetres of a rod of `length` mm heated from 20 °C.
fn elongation(temperature: f64, length: f64) -> f64 {
    ALPHA * length * (temperature - TEMPERATURE.0)
}

fn floats(bytes: &[u8]) -> impl Iterator<Item = f64> + '_ {
    let (chunks, remainder) = bytes.as_chunks::<8>();
    assert!(remainder.is_empty(), "binary64 payload");
    chunks.iter().copied().map(f64::from_le_bytes)
}

/// Uniform variance `(b - a)^2 / 12`.
fn uniform_variance((lower, upper): (f64, f64)) -> f64 {
    (upper - lower) * (upper - lower) / 12.0
}

fn write(root: &Path, prefix: &ArtifactKey<'_>) -> Result<usize, Box<dyn std::error::Error>> {
    let rows = NonZeroU32::new(ROWS).ok_or("rows")?;
    let study = study(Seed::new(SEED), rows)?;
    let header = StudyHeader {
        stream: SplitMix64::VERSION,
        seed: Seed::new(SEED),
        rows: NonZeroU64::from(rows),
        input_columns: NonZeroU64::new(2).ok_or("columns")?,
        output_columns: NonZeroU64::MIN,
    };
    let mut inputs = Vec::with_capacity(study.sample_count() * 16);
    let mut responses = Vec::with_capacity(study.sample_count() * 8);
    for index in 0..study.sample_count() {
        let [temperature, length] = *study.sample(index)?.values();
        inputs.extend_from_slice(&temperature.to_le_bytes());
        inputs.extend_from_slice(&length.to_le_bytes());
        responses.extend_from_slice(&elongation(temperature, length).to_le_bytes());
    }

    let provenance = StudyProvenance {
        model: "rod expansion",
        model_revision: "alpha=1.2e-5/K",
        estimator: "latin hypercube",
        estimator_revision: "tyche-core 0.7",
        source: "study_reader example",
        source_revision: "1",
    };
    let mut provenance_wire = vec![0; provenance.encoded_len()?];
    provenance.encode_into(&mut provenance_wire)?;
    // The design draws independent uniform marginals, so the model
    // covariance is diagonal with the uniform variances.
    let mut covariance_wire = vec![0; StudyCovariance::encoded_len(header.input_columns)?];
    StudyCovariance::encode_into(
        StudyCovarianceKind::Model,
        header.input_columns,
        &[uniform_variance(TEMPERATURE), 0.0, uniform_variance(LENGTH)],
        &mut covariance_wire,
    )?;
    let mut marginal_wire = vec![0; StudyMarginals::encoded_len(header.input_columns)?];
    StudyMarginals::encode_into(
        header.input_columns,
        &[
            StudyMarginal::Uniform {
                lower: TEMPERATURE.0,
                upper: TEMPERATURE.1,
            },
            StudyMarginal::Uniform {
                lower: LENGTH.0,
                upper: LENGTH.1,
            },
        ],
        &mut marginal_wire,
    )?;
    let sections = StudyStatisticsSections {
        provenance: &provenance_wire,
        covariance: &covariance_wire,
        marginals: &marginal_wire,
    };
    let mut statistics = vec![0; sections.encoded_len()?];
    sections.encode_into(header.input_columns, &mut statistics)?;
    let mut metadata = vec![0; SCHEMA.encoded_len(&statistics)?];
    SCHEMA.encode_into(header, &statistics, &mut metadata)?;

    let mut store = FsStore::open(root)?;
    ConsusArchive::new(&mut store).write_study_with_metadata(
        prefix,
        header,
        StudyPayload {
            metadata: &metadata,
            inputs: &inputs,
            responses: &responses,
        },
        SCHEMA,
    )?;
    Ok(metadata.len() + inputs.len() + responses.len())
}

fn read_and_check(
    root: &Path,
    prefix: &ArtifactKey<'_>,
    budget: usize,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut store = FsStore::open(root)?;
    let archive = ConsusArchive::new(&mut store);
    let record = archive.read_study_with_metadata(prefix, budget, SCHEMA)?;
    let metadata = record.study_metadata(SCHEMA)?;
    let header = record.header;
    assert_eq!(header.stream, SplitMix64::VERSION);
    assert_eq!(metadata.coordinates.inputs, INPUTS);
    assert_eq!(metadata.coordinates.responses, RESPONSES);
    let statistics = metadata.statistics;
    assert_eq!(statistics.provenance.model, "rod expansion");
    assert_eq!(statistics.covariance.kind(), StudyCovarianceKind::Model);
    assert_eq!(statistics.covariance.entry(1, 0), Some(0.0));
    assert_eq!(
        statistics.covariance.entry(0, 0),
        Some(uniform_variance(TEMPERATURE))
    );
    assert_eq!(
        statistics.marginals.entry(1),
        Some(StudyMarginal::Uniform {
            lower: LENGTH.0,
            upper: LENGTH.1,
        })
    );

    // Regenerate the design from the archived seed alone and require every
    // recovered input and response to match bit for bit.
    let rows = NonZeroU32::new(u32::try_from(header.rows.get())?).ok_or("rows")?;
    let replay = study(header.seed, rows)?;
    let mut recovered_inputs = floats(&record.inputs);
    let mut recovered_responses = floats(&record.responses);
    let mut sum = 0.0;
    for index in 0..replay.sample_count() {
        let [temperature, length] = *replay.sample(index)?.values();
        let recorded = [
            recovered_inputs.next().ok_or("inputs")?,
            recovered_inputs.next().ok_or("inputs")?,
        ];
        assert_eq!(
            recorded.map(f64::to_bits),
            [temperature.to_bits(), length.to_bits()]
        );
        let response = recovered_responses.next().ok_or("responses")?;
        assert_eq!(
            response.to_bits(),
            elongation(temperature, length).to_bits()
        );
        sum += response;
    }
    assert!(recovered_inputs.next().is_none() && recovered_responses.next().is_none());
    println!(
        "recovered {} rows of seed {:#018x}; mean elongation {:.9e} mm",
        header.rows,
        header.seed.bits(),
        sum / f64::from(rows.get())
    );
    Ok(())
}

fn reject_inconsistent(
    root: &Path,
    prefix: &ArtifactKey<'_>,
    budget: usize,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut store = FsStore::open(root)?;
    let archive = ConsusArchive::new(&mut store);
    let historical = StudyCoordinates {
        provider_revision: AEQUITAS_0_8_REVISION,
        ..SCHEMA
    };
    assert!(matches!(
        archive.read_study_with_metadata(prefix, budget, historical),
        Err(StudyArchiveError::Metadata(
            StudyMetadataError::ProviderRevision
        ))
    ));
    let reordered = [INPUTS[1], INPUTS[0]];
    assert!(matches!(
        archive.read_study_with_metadata(
            prefix,
            budget,
            StudyCoordinates {
                inputs: &reordered,
                ..SCHEMA
            }
        ),
        Err(StudyArchiveError::Metadata(
            StudyMetadataError::Coordinate {
                response: false,
                column: 0,
                ..
            }
        ))
    ));
    assert!(matches!(
        archive.read_study_with_metadata(prefix, budget - 1, SCHEMA),
        Err(StudyArchiveError::PayloadLimitExceeded { .. })
    ));
    drop(archive);

    let directory = root.join("study").join("rod");
    let mut responses = fs::read(directory.join("responses"))?;
    responses[0] ^= 1;
    fs::write(directory.join("responses"), &responses)?;
    let archive = ConsusArchive::new(&mut store);
    assert!(matches!(
        archive.read_study_with_metadata(prefix, budget, SCHEMA),
        Err(StudyArchiveError::ChecksumMismatch {
            artifact: "responses"
        })
    ));
    drop(archive);

    fs::remove_file(directory.join("inputs"))?;
    let archive = ConsusArchive::new(&mut store);
    assert!(matches!(
        archive.read_study_with_metadata(prefix, budget, SCHEMA),
        Err(StudyArchiveError::Provider(_))
    ));
    println!("rejected provider revision, column order, budget, corruption and absence");
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let nonce = SystemTime::now().duration_since(UNIX_EPOCH)?.as_nanos();
    let root =
        std::env::temp_dir().join(format!("tyche-study-reader-{}-{nonce}", std::process::id()));
    fs::create_dir(&root)?;
    let prefix = ArtifactKey::borrowed("study/rod")?;
    let result = write(&root, &prefix).and_then(|budget| {
        read_and_check(&root, &prefix, budget)?;
        reject_inconsistent(&root, &prefix, budget)
    });
    fs::remove_dir_all(&root)?;
    result
}
