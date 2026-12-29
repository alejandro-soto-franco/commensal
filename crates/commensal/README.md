# commensal

Rust core for gut-commensal amplicon processing, consortium dynamics and receptor
kinetics. See the repository README for scope and current limitations.

The generic lifetime module consumes the public Ermak 0.4.0 marked observation
type and refuses to normalize a right-censored sample to an unrestricted mean.
This is a numerical contract, not a biological inference.

Apache-2.0.
