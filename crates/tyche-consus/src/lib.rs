//! Consus-backed artifact adaptation for Tyche.

#![forbid(unsafe_code)]
#![deny(missing_docs)]

mod archive;
mod contract;
mod covariance;
mod key;
mod marginals;
mod provenance;
mod schema;
mod statistics_metadata;
mod study_metadata;

pub use aequitas::unit::CoordinateDescriptor;

pub use archive::ConsusArchive;
pub use contract::{ArtifactRead, ArtifactWrite};
pub use covariance::{StudyCovariance, StudyCovarianceError, StudyCovarianceKind};
pub use key::{ArtifactKey, ArtifactKeyError};
pub use marginals::{StudyMarginal, StudyMarginalError, StudyMarginals};

pub use provenance::{StudyProvenance, StudyProvenanceError};
pub use schema::{StudyArchiveError, StudyHeader, StudyPayload, StudyRecord};
pub use statistics_metadata::{
    StudyStatisticsError, StudyStatisticsMetadata, StudyStatisticsSections,
};
pub use study_metadata::{StudyCoordinates, StudyMetadata, StudyMetadataError};
