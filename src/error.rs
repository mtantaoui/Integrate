//! The error type shared by the fallible parts of this crate.

use std::fmt;

/// Error returned by the fallible functions and constructors of this crate.
///
/// New variants may be added in any release, so a `match` on this type
/// needs a wildcard arm.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum IntegrateError {
    /// The requested number of nodes, points or randomizations is not valid,
    /// e.g. zero.
    InvalidOrder,
    /// A limit of integration is infinite or NaN.
    InvalidLimits,
    /// An adaptive method reached its minimum step size, or the resolution of
    /// the floating-point type, before meeting the requested tolerance.
    ToleranceNotReached,
    /// The number of dimensions is zero, or too large for the method.
    InvalidDimension,
}

impl fmt::Display for IntegrateError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            IntegrateError::InvalidOrder => "invalid number of nodes, points or randomizations",
            IntegrateError::InvalidDimension => "invalid number of dimensions",
            IntegrateError::InvalidLimits => "integration limits must be finite",
            IntegrateError::ToleranceNotReached => {
                "minimum step size reached before the requested tolerance was met"
            }
        })
    }
}

impl std::error::Error for IntegrateError {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn converts_to_a_boxed_error() {
        fn fails(e: IntegrateError) -> Result<(), Box<dyn std::error::Error + Send + Sync>> {
            Err(e)?
        }

        for e in [
            IntegrateError::InvalidOrder,
            IntegrateError::InvalidDimension,
            IntegrateError::InvalidLimits,
            IntegrateError::ToleranceNotReached,
        ] {
            let boxed = fails(e.clone()).unwrap_err();
            assert_eq!(boxed.to_string(), e.to_string());
            assert_eq!(boxed.downcast_ref::<IntegrateError>(), Some(&e));
        }
    }
}
