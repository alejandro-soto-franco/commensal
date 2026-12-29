//! Generic lifetime scaling from marked finite-horizon observations.
//! A right-censored duration is a lower bound, not an event time.
pub use ermak::kinetics::EscapeObservation;

/// Rescale complete observed step counts to an externally supplied mean.
/// This is a model normalization, not an estimator of an unobserved tail.
/// Rejects any right-censored observation, even when all observed times
/// happen to equal the horizon.
pub fn rescale_uncensored(
    obs: &[EscapeObservation],
    target_mean: f64,
) -> Result<Vec<f64>, &'static str> {
    if obs.is_empty() || !target_mean.is_finite() || target_mean <= 0.0 {
        return Err("invalid sample or target mean");
    }
    if obs.iter().any(|o| o.steps == 0 || !o.escaped) {
        return Err("incomplete lifetime sample: uncensored normalization is unidentified");
    }
    let total: u128 = obs.iter().map(|o| o.steps as u128).sum();
    let mean = total as f64 / obs.len() as f64;
    let scaled: Vec<f64> = obs
        .iter()
        .map(|o| target_mean * (o.steps as f64 / mean))
        .collect();
    if scaled.iter().any(|x| !x.is_finite() || *x <= 0.0) {
        return Err("rescaled lifetime is not representable");
    }
    Ok(scaled)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn event_at_horizon_is_not_censoring() {
        let a = [EscapeObservation {
            steps: 8,
            escaped: true,
        }; 4];
        assert_eq!(rescale_uncensored(&a, 12.).unwrap(), vec![12.; 4]);
        let mut b = a;
        b[0].escaped = false;
        assert!(rescale_uncensored(&b, 12.).is_err());
    }
    #[test]
    fn complete_sample_preserves_relative_shape_and_mean() {
        let obs = [1, 2, 5, 8].map(|steps| EscapeObservation {
            steps,
            escaped: true,
        });
        let scaled = rescale_uncensored(&obs, 20.).unwrap();
        assert_eq!(scaled, vec![5., 10., 25., 40.]);
        assert_eq!(scaled.iter().sum::<f64>() / 4., 20.);
    }
    #[test]
    fn invalid_target_and_empty_sample_fail_closed() {
        assert!(rescale_uncensored(&[], 1.).is_err());
        assert!(
            rescale_uncensored(
                &[EscapeObservation {
                    steps: 1,
                    escaped: true
                }],
                f64::NAN
            )
            .is_err()
        );
    }
}
