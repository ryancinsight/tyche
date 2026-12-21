# Study archive schema 1 (candidate)

Tyche defines the logical study record, Consus owns storage and CRC-32.
A fresh exclusively owned prefix receives metadata, input and response
payloads, followed by a fixed-size manifest. Existing keys (including
partial writes) are rejected. The caller must ensure exclusive access:
this is not atomic create-if-absent or crash durability.

All manifest fields are little endian. Offsets are bytes.

| Offset | Field | Size |
| --- | --- | --- |
| 0 | ASCII TYCHSTDY | 8 |
| 8 | Schema version = 1 | 4 |
| 12 | Nonzero stream version | 4 |
| 16 | Seed | 8 |
| 24 | Positive row count | 8 |
| 32 | Positive input width | 8 |
| 40 | Positive response width | 8 |
| 48 | Metadata byte count | 8 |
| 56 | Metadata CRC-32 | 4 |
| 60 | Inputs CRC-32 | 4 |
| 64 | Responses CRC-32 | 4 |
| 68 | CRC-32 of bytes 0 through 67 | 4 |

Arrays are contiguous row-major little-endian binary64 bit patterns.
Exact shape and byte lengths are validated with checked integer arithmetic.
Metadata is opaque in this increment: structured distributions, units,
covariance, model identity and estimator provenance remain subsequent
schema work. Unknown stream versions can be recovered, not necessarily
executed. No interpretation or canonicalization of NaN or signed zero
is performed. CRC-32 is accidental-corruption detection, not cryptographic
authentication or a proof against collisions. Swapping differing arrays
with distinct CRCs fails even when lengths agree.

The reader checks the manifest first, then the three expected keys. A
missing manifest or payload, unsupported version, incorrect length or
checksum fails. Store calls may allocate provider-owned vectors; the
writer borrows byte slices and does not make a second payload copy.
The reader takes ownership of those vectors. No unbounded allocation is
performed from a claimed manifest length alone; provider read limits are
still provider-owned.

Run `cargo test --locked -p tyche-consus --test archive_roundtrip study_schema_roundtrip_and_corruption`
and `cargo run --locked -p tyche-uncertainty --example study_schema`.
This is a first format slice, not closure of TYCHE-005. Next: structured
metadata, a filesystem reopen/independent reader, interrupted-write
negative controls, resource bounds and cross-platform qualification.

Independent byte oracle for the fixture (Python `struct.pack('<8sIIQQQQQIII', ...)` and `zlib.crc32`): metadata length 17, metadata CRC `4205200c`, inputs CRC `7ba3895f`, responses CRC `d539d16f`, manifest CRC `b172fcc9`. The regression compares all 72 bytes, so reader/writer agreement alone cannot satisfy it.

The writer now checks key existence through Consus without reading or copying existing payloads. The fault-injection test fails the provider before each write, including the manifest write, and verifies exact write order, absence of the manifest and retry rejection for partial records. A filesystem test independently reads the physical bytes, reopens the archive and rejects swapped equal-length responses. This qualifies orderly persistence and failure ordering, not crash durability.

The caller can now use `read_study_with_limit` to bound declared aggregate metadata/input/response bytes before any payload request. Checked addition rejects overflow. The exact 49-byte example succeeds at 49 and fails at 48, including when the first payload is absent. The guard adds constant-size arithmetic and no extra allocation or storage calls. The Store interface still returns owned vectors; this is not a bound on bytes allocated by a malformed or hostile provider. Provider-level bounded reads and structured metadata remain open. Native predecessor, one-byte-limit mutation and restored regression are required by the schema workflow; evidence pending.

## Structured provenance metadata (candidate)

The adapter now exposes `StudyProvenance`, a borrowed versioned record of model, estimator and input-source identifiers and their exact revisions. It does not define or replace Aequitas unit semantics. The wire starts with eight ASCII bytes `TYCHPROV`, followed by little-endian u32 version 1, then six fields in model/model revision/estimator/estimator revision/source/source revision order. Each field is a little-endian u32 UTF-8 byte length followed by nonempty UTF-8 bytes. Truncation, unknown versions, empty fields, invalid UTF-8, overflowing lengths and trailing bytes are refused. Encoding requires exact caller-owned storage and validates it before writes; decoding borrows the original bytes. Wire fixture: six identifiers with lengths 5, 2, 4, 3, 7, 2 occupy 12 + 24 + 23 = 59 bytes. The archive remains a schema-1 container supporting opaque metadata; callers must explicitly decode provenance. Identifiers are not authentication or proof of immutable source availability. Distribution, covariance and typed unit metadata remain open; this codec is not the complete study schema. Run `cargo test --locked -p tyche-consus --test study_provenance` and the updated `study_schema` example. Native qualification pending.

The structured reader `read_study_statistics_with_limit` applies the same declared budget, manifest and metadata CRC as the opaque reader, then validates the statistical envelope before requesting either array. A CRC-valid unsupported envelope with a missing input is rejected as statistical metadata, not as a missing array. On that invalid path no numeric payload is fetched or allocated by Tyche; valid reads add one borrowed metadata scan and no extra payload copy. The recovered owned record can still be explicitly decoded for a borrowed view. Opaque legacy reading is unchanged. This is not a hostile-provider allocation bound or physical-unit validation. Native predecessor and bypass mutation evidence pending.

## Physical coordinates

A complete study uses the TYCHMETA v1 envelope. It wraps the existing
statistical record and one Aequitas descriptor per input and response column.
Matrix values, marginal parameters and covariance entries stay in the supplied
column coordinates. Means and fixed or uniform locations use point conversions
where applicable. Normal standard deviations use only the input scale, and
covariance uses the product of the corresponding input scales.

| Field | Encoding |
| --- | --- |
| Magic and version | Eight ASCII bytes TYCHMETA, then little-endian u32 version 1 |
| Aequitas provider revision | 20 raw bytes of the provider Git commit identifier |
| Statistical record | Little-endian u64 byte length, then the complete TYCHSTAT record |
| Input descriptors | In input matrix order, each with a little-endian u16 length followed by one Aequitas record |
| Response descriptors | Same framing, in response matrix order |

The manifest supplies both column counts. On replay, pass the revision and the
expected descriptor for each column from the study specification. Aequitas
verifies each descriptor, including its semantic identity, point or interval
role, and exact coefficients. A provider revision or position mismatch fails
before the numeric payloads are requested. The typed writer validates before
creating artifacts. The opaque and statistical-only readers still accept
their respective older metadata records.

Version 1 records the canonical coordinate mapping. Equivalent unit spellings
or equivalent named and composed units have the same identity. The provider
revision identifies the contract used to construct the study schema.

The descriptors come from the registry Aequitas 0.12.0 package. Its AEQCOORD
v1 record is unchanged from 0.8.0 for every semantic tag that 0.8.0 knew, so
the frozen TYCHMETA fixture bytes are identical apart from the 20-byte provider
revision. Aequitas 0.12 adds point coordinates for `position` and
`absolute_pressure` (and refuses a point `pressure_difference`); a 0.8 reader
does not know those names and rejects them as unknown semantics. Archives
recorded against an earlier provider revision stay readable by passing that
revision in `StudyCoordinates`.

`cargo run -p tyche-uncertainty --example study_reader` is the independent
reader: it writes a Latin hypercube study with its complete TYCHMETA metadata
to a filesystem store, reopens it, validates the physical schema before the
arrays are requested, regenerates every design point from the recorded seed
and requires bit-identical inputs and responses. It then shows that a
different provider revision, a reordered schema, a one-byte-short budget, a
corrupted response payload and a missing input payload are each refused.
