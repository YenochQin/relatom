//! Suite-owned native CSF descriptor reader; no Python or generator dependency.
mod application_config;
#[cfg(feature = "descriptor-ffi")]
pub mod descriptor_ffi;
pub mod descriptor_reader;
#[path = "descriptor_transport.rs"]
pub mod descriptor_schema;
#[cfg(feature = "descriptor-ffi")]
mod lbl_header;
#[cfg(all(unix, feature = "state-file-ffi"))]
mod state_file_ffi;
#[cfg(all(unix, feature = "state-file-ffi"))]
mod ci_store;
