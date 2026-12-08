//! Shared identity fields for sealed bench and doctor evidence.

use crate::verify::{
    descriptor::Descriptor,
    host::{self, Host},
    report::Json,
};

pub fn identity_fields(
    descriptor: &Descriptor,
    host: &Host,
    tier: Option<&str>,
    reference_identity: Option<&str>,
    energy_source_class: Option<&str>,
) -> Vec<(&'static str, Json)> {
    let chip = host.gpu.as_deref().filter(|name| !name.is_empty()).unwrap_or(&host.cpu);
    vec![
        ("pipeline", Json::str(&descriptor.id)),
        ("descriptor_sha256", Json::str(&descriptor.sha256)),
        ("reference_identity", Json::opt_str(reference_identity)),
        ("tier", Json::opt_str(tier)),
        (
            "hardware_class",
            Json::obj(vec![
                ("chip_model", Json::str(chip)),
                ("memory_tier_gib", Json::Int(host.memory_gib as i64)),
                ("backend", Json::str(&host.gpu_backend)),
            ]),
        ),
        ("energy_source_class", Json::opt_str(energy_source_class)),
        ("machine_fingerprint", Json::str(host::machine_fingerprint())),
    ]
}
