//! Capture the source commit hash at BUILD time for the run
//! manifest (`brakecheck-cli` embeds it via
//! `option_env!("BRAKECHECK_GIT_HASH")`). The binary never
//! shells out to git at runtime. When git or a checkout is
//! unavailable, no env is emitted and the manifest's
//! git_commit degrades to null.

use std::process::Command;

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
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
