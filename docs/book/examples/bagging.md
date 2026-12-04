# Example: Bagging

**Source**: crates/tyche-core/examples/book_bagging.rs

Fits a mean-of-resample model over bootstrap replicates, replays each resample
through an independent integer sum, and asserts the retained states, the fit
count and the bagged mean.

## Source

```rust
{{#include ../../../crates/tyche-core/examples/book_bagging.rs}}
```
