// The label a record gives the machine it was made on. Never its network name.
//
// Included with `#[path = "../_sweeplib/host_label.rs"] mod host_label;`.
// `sweeplib.host_label` is the same rule in Python, and so are
// `field_efvm_output::bench::host_name` and `field_efvm_verify::case_runner::host`.

/// `MAC_RUN_HOST` if it is set and not empty, else `<os>-<arch>`, for example
/// `linux-x86_64` or `macos-arm64`.
#[allow(dead_code)]
pub fn host_label() -> String {
    given().unwrap_or_else(platform)
}

/// Like [`host_label`], but different on different machines of one platform.
///
/// For a benchmark that refuses to combine rows from two machines. A machine
/// without a label also gets six hex digits of a hash of its random machine
/// identifier, which tell it apart and say nothing about which one it is. The bare
/// platform name counts as no label: `mac-run` gives it to every Mac it has no
/// label for.
#[allow(dead_code)]
pub fn machine_label() -> String {
    machine_label_for(given().as_deref(), machine_seed().as_deref())
}

/// [`machine_label`] for a given label and machine identifier.
#[allow(dead_code)]
pub fn machine_label_for(given: Option<&str>, seed: Option<&str>) -> String {
    let bare = platform();
    match (given.filter(|label| !label.is_empty() && *label != bare), seed) {
        (Some(label), _) => label.to_string(),
        (None, Some(seed)) => format!("{bare}-{:06x}", tag(seed)),
        (None, None) => bare,
    }
}

fn given() -> Option<String> {
    let label = std::env::var("MAC_RUN_HOST").ok()?.trim().to_string();
    (!label.is_empty()).then_some(label)
}

/// `<os>-<arch>`, for example `linux-x86_64`.
pub fn platform() -> String {
    match (std::env::consts::OS, std::env::consts::ARCH) {
        // Apple's own name for the architecture, as `uname -m` prints it.
        ("macos", "aarch64") => "macos-arm64".to_string(),
        (os, arch) => format!("{os}-{arch}"),
    }
}

/// The operating system's random machine identifier.
fn machine_seed() -> Option<String> {
    if let Ok(id) = std::fs::read_to_string("/etc/machine-id") {
        if !id.trim().is_empty() {
            return Some(id.trim().to_string());
        }
    }
    let out = std::process::Command::new("ioreg")
        .args(["-rd1", "-c", "IOPlatformExpertDevice"])
        .output()
        .ok()?;
    let text = String::from_utf8_lossy(&out.stdout).into_owned();
    let line = text.lines().find(|l| l.contains("IOPlatformUUID"))?;
    Some(line.trim().to_string())
}

/// 24 bits of the FNV-1a hash of `seed`.
fn tag(seed: &str) -> u64 {
    let hash = seed.bytes().fold(0xcbf2_9ce4_8422_2325_u64, |h, b| {
        (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
    });
    (hash ^ (hash >> 32)) & 0xff_ffff
}
