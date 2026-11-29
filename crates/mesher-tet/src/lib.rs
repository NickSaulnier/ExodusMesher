//! Volume meshing kernels: isosurface stuffing (Labelle and Shewchuk, 2007)
//! and incremental Delaunay tetrahedralization (Bowyer-Watson), the base of
//! the constrained Delaunay kernel (Milestone 8).

pub mod cdt;
pub mod chamfer;
pub mod conforming;
pub mod delaunay;
mod fxhash;
pub mod grade;
mod graded;
pub mod improve;
pub mod layer_core;
pub mod layers;
pub mod prof;
pub mod quality;
pub mod refine;
pub mod remesh;
pub mod sizing;
pub mod smooth;
pub mod stuffing;
pub mod wrap;

pub use conforming::{ConformingError, ConformingMesh, ConformingParams, Stall, conforming_mesh};
pub use delaunay::{Delaunay, DelaunayError, Inserted, Tetrahedralization, delaunay};
pub use grade::{GradeParams, GradeStats, Graded, grade};
pub use improve::{ImproveParams, ImproveStats, Improved, improve};
pub use quality::{FvQuality, WorstAt, dihedral_angles, dihedral_range, fv_quality};
pub use remesh::{RemeshError, RemeshParams, Remeshed, remesh};
pub use sizing::{SizeField, SizingParams};
pub use smooth::{SmoothParams, SmoothStats, smooth_slivers};
pub use stuffing::{Stuffed, StuffingError, StuffingParams, stuff, stuff_graded};
pub use wrap::{WrapError, WrapParams, Wrapped, wrap};
