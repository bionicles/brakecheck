//! Print the Parquet schema + row count of each downloaded Open
//! Targets dataset (inspection step for the full drug-layer build).
use std::fs::File;
use std::path::PathBuf;

use parquet::file::reader::{FileReader, SerializedFileReader};
use parquet::schema::printer::print_schema;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let repo = root.join("../../data/opentargets-full");
    let base = if repo.exists() {
        repo
    } else {
        root.join("../../../data/opentargets-full")
    };
    for name in [
        "drug_mechanism_of_action",
        "drug_molecule",
        "disease",
        "clinical_indication",
        "target",
        "drug_warning",
        "baseline_expression",
    ] {
        let path = base.join(name).join("00000000.parquet");
        let reader = SerializedFileReader::new(File::open(&path)?)?;
        let md = reader.metadata();
        println!("=== {name} ({} rows)", md.file_metadata().num_rows());
        let mut out: Vec<u8> = Vec::new();
        print_schema(&mut out, md.file_metadata().schema_descr().root_schema());
        println!("{}", String::from_utf8_lossy(&out));
    }
    Ok(())
}
