//! The label that lets a benchmark refuse rows from two machines.

#[path = "../examples/_sweeplib/host_label.rs"]
mod host_label;
use host_label::{machine_label_for, platform};

#[test]
fn a_given_label_is_kept() {
    assert_eq!(machine_label_for(Some("macos-arm64-a"), Some("seed")), "macos-arm64-a");
}

#[test]
fn unlabelled_machines_of_one_platform_differ() {
    let bare = platform();
    // `mac-run` gives a machine it has no label for the bare platform name.
    for given in [None, Some(""), Some(bare.as_str())] {
        let one = machine_label_for(given, Some("seed 1"));
        let two = machine_label_for(given, Some("seed 2"));
        assert_ne!(one, two, "given {given:?}");
        assert!(one.starts_with(&format!("{bare}-")), "{one}");
        assert!(!one.contains("seed"), "{one}");
    }
    assert_eq!(machine_label_for(None, None), bare);
}
