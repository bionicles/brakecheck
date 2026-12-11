//! The run manifest: `manifest.json`, written LAST into an
//! influence run folder. It is the machine-checkable version of
//! the same facts the report.md provenance stamp renders for
//! humans, generated from the same values (the CLI builds one
//! Provenance and one Manifest out of a single set of measured
//! numbers). The manifest lists every other artifact in the
//! folder with its SHA-256 and byte size; it does not hash
//! itself.
//!
//! SHA-256 is implemented here in the small: the workspace's
//! lockfile carries no hashing crate, and one digest function
//! does not justify a new dependency. The implementation is
//! pinned by known-answer tests below.

use std::collections::BTreeMap;
use std::path::Path;

use serde::Serialize;

use crate::Result;

/// Tool identity: crate name and version from the CLI crate's
/// Cargo metadata, plus the source commit captured at build
/// time by the CLI's build.rs (None when unavailable, e.g. a
/// build outside a git checkout).
#[derive(Debug, Clone, Serialize)]
pub struct ToolInfo {
    pub name: String,
    pub version: String,
    pub git_commit: Option<String>,
}

/// What the run was asked to do.
#[derive(Debug, Clone, Serialize)]
pub struct RunInfo {
    /// YYYYMMDD-HHMMSS (UTC), the same stamp as the folder name.
    pub timestamp: String,
    pub readout: String,
    pub max_hops: usize,
    /// Canonical tissue name when `--tissue` filtered the run.
    pub tissue: Option<String>,
    pub no_drugs: bool,
    /// The exact command line the run was invoked with.
    pub command_line: String,
}

/// The analyzed signed edge graph: source location, canonical SHA-256
/// fingerprint of the analyzed graph itself (independent of working
/// directory), optional raw source-file SHA-256 when an edge file is
/// also present, and its headline counts.
#[derive(Debug, Clone, Serialize)]
pub struct EdgesInput {
    pub path: String,
    pub sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source_file_sha256: Option<String>,
    pub edges: usize,
    pub genes: usize,
}

/// The directory store the drug layer was read from. A store is
/// a directory, not a file, so it carries counts instead of a
/// hash.
#[derive(Debug, Clone, Serialize)]
pub struct StoreInput {
    pub path: String,
    pub drugs: usize,
    pub diseases: usize,
}

/// The drug-mechanisms file, when the run read one. (The
/// influence run reads its drug layer from the store, so for it
/// this is null; the field exists for runs that do read the
/// file.)
#[derive(Debug, Clone, Serialize)]
pub struct MechanismsInput {
    pub path: String,
    pub sha256: String,
    pub drugs: usize,
    pub diseases: usize,
}

/// The tissue sidecar, when present.
#[derive(Debug, Clone, Serialize)]
pub struct TissueInput {
    pub path: String,
    pub sha256: String,
    pub genes: usize,
    pub tissues: usize,
}

/// The drug-warnings sidecar, when present.
#[derive(Debug, Clone, Serialize)]
pub struct WarningsInput {
    pub path: String,
    pub sha256: String,
    pub drugs_with_warnings: usize,
    pub warnings: usize,
}

/// Every input the run consumed, hashed at read time from the
/// bytes actually read.
#[derive(Debug, Clone, Serialize)]
pub struct Inputs {
    pub edges: EdgesInput,
    pub store: Option<StoreInput>,
    pub mechanisms: Option<MechanismsInput>,
    pub tissue_sidecar: Option<TissueInput>,
    pub warnings_sidecar: Option<WarningsInput>,
}

/// One artifact in the run folder.
#[derive(Debug, Clone, Serialize, PartialEq, Eq)]
pub struct ArtifactInfo {
    pub sha256: String,
    pub bytes: u64,
}

/// The manifest document.
#[derive(Debug, Clone, Serialize)]
pub struct Manifest {
    pub tool: ToolInfo,
    pub run: RunInfo,
    pub inputs: Inputs,
    /// File name -> hash and size, for every artifact in the
    /// folder except manifest.json itself.
    pub artifacts: BTreeMap<String, ArtifactInfo>,
}

/// Hash and size each named artifact in `dir`.
pub fn hash_artifacts(dir: &Path, names: &[String]) -> Result<BTreeMap<String, ArtifactInfo>> {
    let mut out = BTreeMap::new();
    for name in names {
        let bytes = std::fs::read(dir.join(name))?;
        out.insert(
            name.clone(),
            ArtifactInfo {
                sha256: sha256_hex(&bytes),
                bytes: bytes.len() as u64,
            },
        );
    }
    Ok(out)
}

/// Write manifest.json into `dir`. Call this after every other
/// artifact exists: the manifest is always the last file in the
/// folder.
pub fn write_manifest(dir: &Path, manifest: &Manifest) -> Result<()> {
    let text = serde_json::to_string_pretty(manifest)?;
    std::fs::write(dir.join("manifest.json"), text + "\n")?;
    Ok(())
}

// ------------------------------------------------------------------
// SHA-256 (FIPS 180-4), implemented in the small; see module note.

const K: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];

/// SHA-256 of `data`, lowercase hex.
pub fn sha256_hex(data: &[u8]) -> String {
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
        0x5be0cd19,
    ];
    let bit_len = (data.len() as u64).wrapping_mul(8);
    let mut msg = data.to_vec();
    msg.push(0x80);
    while msg.len() % 64 != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&bit_len.to_be_bytes());

    for chunk in msg.chunks(64) {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([
                chunk[4 * i],
                chunk[4 * i + 1],
                chunk[4 * i + 2],
                chunk[4 * i + 3],
            ]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let (mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh) =
            (h[0], h[1], h[2], h[3], h[4], h[5], h[6], h[7]);
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let t1 = hh
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let t2 = s0.wrapping_add(maj);
            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = b;
            b = a;
            a = t1.wrapping_add(t2);
        }
        h[0] = h[0].wrapping_add(a);
        h[1] = h[1].wrapping_add(b);
        h[2] = h[2].wrapping_add(c);
        h[3] = h[3].wrapping_add(d);
        h[4] = h[4].wrapping_add(e);
        h[5] = h[5].wrapping_add(f);
        h[6] = h[6].wrapping_add(g);
        h[7] = h[7].wrapping_add(hh);
    }

    let mut out = String::with_capacity(64);
    for word in h {
        out.push_str(&format!("{word:08x}"));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::sha256_hex;

    #[test]
    fn sha256_known_answers() {
        assert_eq!(
            sha256_hex(b""),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            sha256_hex(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        // 56-byte vector: exercises the two-block padding edge.
        assert_eq!(
            sha256_hex(b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"),
            "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
        );
        // 1,000,000 x 'a': many blocks.
        let big = vec![b'a'; 1_000_000];
        assert_eq!(
            sha256_hex(&big),
            "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0"
        );
    }
}
