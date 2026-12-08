//! Small `std`-only wall-clock budget check, kept self-contained so standalone
//! runners can include it directly without depending on the rest of
//! `field_efvm_output`.

/// Return `true` if `elapsed_s` has exceeded a positive finite wall-clock
/// budget `cap_s`.
///
/// A non-positive (`<= 0.0`) or non-finite (`NaN`, `±inf`) `cap_s` disables the
/// cap and always returns `false`.
pub fn cap_exceeded(elapsed_s: f64, cap_s: f64) -> bool {
    cap_s > 0.0 && cap_s.is_finite() && elapsed_s > cap_s
}

#[cfg(test)]
mod tests {
    use super::cap_exceeded;

    #[test]
    fn expires_when_elapsed_exceeds_positive_budget() {
        assert!(cap_exceeded(10.001, 10.0));
        assert!(cap_exceeded(20.0, 10.0));
        assert!(cap_exceeded(f64::INFINITY, 10.0));
    }

    #[test]
    fn does_not_expire_at_or_below_positive_budget() {
        assert!(!cap_exceeded(0.0, 10.0));
        assert!(!cap_exceeded(9.999, 10.0));
        assert!(!cap_exceeded(10.0, 10.0));
    }

    #[test]
    fn disabled_cap_never_expires() {
        assert!(!cap_exceeded(0.0, 0.0));
        assert!(!cap_exceeded(100.0, 0.0));
        assert!(!cap_exceeded(100.0, -5.0));
        assert!(!cap_exceeded(100.0, f64::INFINITY));
        assert!(!cap_exceeded(100.0, f64::NEG_INFINITY));
        assert!(!cap_exceeded(100.0, f64::NAN));
    }
}
