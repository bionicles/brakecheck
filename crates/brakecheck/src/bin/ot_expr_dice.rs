//! One-off check: why did no DICE rows land in the tissue sidecar?
//! Count DICE bulk-RNA-seq TPM rows in part 0 by whether the tissue
//! label and the cell-type label are present.
use std::fs::File;
use std::path::PathBuf;

use arrow::array::{Array, Float64Array, LargeStringArray};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::arrow::ProjectionMask;

type BoxErr = Box<dyn std::error::Error + Send + Sync>;

fn main() -> Result<(), BoxErr> {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let repo = root.join("../../data/opentargets-full/baseline_expression/00000000.parquet");
    let path = if repo.exists() {
        repo
    } else {
        root.join("../../../data/opentargets-full/baseline_expression/00000000.parquet")
    };
    let builder = ParquetRecordBatchReaderBuilder::try_new(File::open(&path)?)?;
    let mask = ProjectionMask::columns(
        builder.parquet_schema(),
        vec![
            "datasourceId",
            "datatypeId",
            "unit",
            "tissueBiosampleFromSource",
            "celltypeBiosampleFromSource",
            "median",
        ],
    );
    let reader = builder
        .with_projection(mask)
        .with_batch_size(65_536)
        .build()?;
    let (mut dice, mut dice_med, mut dice_tissue, mut dice_cell, mut dice_both) =
        (0usize, 0usize, 0usize, 0usize, 0usize);
    for batch in reader {
        let batch = batch?;
        let get = |n: &str| {
            batch
                .column_by_name(n)
                .and_then(|c| c.as_any().downcast_ref::<LargeStringArray>())
                .expect("column")
        };
        let ds = get("datasourceId");
        let dt = get("datatypeId");
        let un = get("unit");
        let ti = get("tissueBiosampleFromSource");
        let ce = get("celltypeBiosampleFromSource");
        let med = batch
            .column_by_name("median")
            .and_then(|c| c.as_any().downcast_ref::<Float64Array>())
            .expect("median");
        for i in 0..batch.num_rows() {
            if ds.is_null(i) || ds.value(i) != "DICE" {
                continue;
            }
            if dt.is_null(i)
                || dt.value(i) != "bulk rna-seq"
                || un.is_null(i)
                || un.value(i) != "TPM"
            {
                continue;
            }
            dice += 1;
            if !med.is_null(i) && med.value(i) >= 1.0 {
                dice_med += 1;
                let has_t = !ti.is_null(i) && !ti.value(i).is_empty();
                let has_c = !ce.is_null(i) && !ce.value(i).is_empty();
                if has_t {
                    dice_tissue += 1;
                }
                if has_c {
                    dice_cell += 1;
                }
                if has_t && has_c {
                    dice_both += 1;
                }
            }
        }
    }
    println!(
        "DICE TPM rows in part 0: {}; with median >= 1: {}; of those, tissue label present: {}, cell-type label present: {}, both: {}",
        dice, dice_med, dice_tissue, dice_cell, dice_both
    );
    Ok(())
}
