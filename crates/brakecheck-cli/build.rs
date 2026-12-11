//! Capture the source commit hash at build time for the run
//! manifest (`brakecheck-cli` embeds it via
//! `option_env!("BRAKECHECK_GIT_HASH")`). Re-runs automatically
//! whenever `.git/HEAD` or the checked-out branch ref moves.

use std::path::PathBuf;
use std::process::Command;

fn main() {
    println!("cargo:rerun-if-changed=build.rs");

    let git_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../.git");
    let head = git_dir.join("HEAD");
    if head.is_file() {
        println!("cargo:rerun-if-changed={}", head.display());
        if let Ok(content) = std::fs::read_to_string(&head) {
            if let Some(rel_ref) = content.trim().strip_prefix("ref: ") {
                let ref_path = git_dir.join(rel_ref);
                if ref_path.is_file() {
                    println!("cargo:rerun-if-changed={}", ref_path.display());
                }
            }
        }
    }

    if let Ok(out) = Command::new("git").args(["rev-parse", "HEAD"]).output() {
        if out.status.success() {
            if let Ok(text) = String::from_utf8(out.stdout) {
                let hash = text.trim();
                if !hash.is_empty() {
                    println!("cargo:rustc-env=BRAKECHECK_GIT_HASH={hash}");
                }
            }
        }
    }
}
