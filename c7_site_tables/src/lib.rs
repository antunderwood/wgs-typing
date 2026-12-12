//! Candidate C7: per-species site property tables for CAST (PROPOSED, not in force).
//! See README.md for what this is, what it measured and what it does not settle.
pub mod site_table;
pub use site_table::{
    SiteRecord, SiteTable, SiteTableError, StableComparison, StableRule, TableBuilder,
};
