//! Sample baseline_expression part 0 with the Arrow reader: tally
//! the (datasourceId, datatypeId, unit) combinations and print the
//! rows for one known gene (IL4R, ENSG00000077238), so the tissue
//! sidecar's filter is chosen from the data, not guessed.
use std::collections::BTreeMap;
use std::fs::File;
use std::path::PathBuf;

use arrow::array::{Array, Float64Array, LargeStringArray};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

type BoxErr = Box<dyn std::error::Error + Send + Sync>;

fn col_str<'a>(
    batch: &'a arrow::record_batch::RecordBatch,
    name: &str,
) -> Option<&'a LargeStringArray> {
    batch
        .column_by_name(name)
        .and_then(|c| c.as_any().downcast_ref::<LargeStringArray>())
}

fn main() -> Result<(), BoxErr> {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let repo = root.join("../../data/opentargets-full/baseline_expression/00000000.parquet");
    let path = if repo.exists() {
        repo
    } else {
        root.join("../../../data/opentargets-full/baseline_expression/00000000.parquet")
    };
    let builder = ParquetRecordBatchReaderBuilder::try_new(File::open(&path)?)?;
    let mask = parquet::arrow::ProjectionMask::columns(
        builder.parquet_schema(),
        vec![
            "datasourceId",
            "datatypeId",
            "unit",
            "targetId",
            "tissueBiosampleFromSource",
            "median",
        ],
    );
    let reader = builder
        .with_projection(mask)
        .with_batch_size(65_536)
        .build()?;

    let mut tally: BTreeMap<(String, String, String), usize> = BTreeMap::new();
    let mut total = 0usize;
    let mut shown = 0usize;
    let mut first = true;
    for batch in reader {
        let batch = batch?;
        if first {
            first = false;
            for f in batch.schema().fields() {
                println!("field {} : {:?}", f.name(), f.data_type());
            }
            for (i, c) in batch.columns().iter().enumerate() {
                println!("column {} -> {:?}", i, c.data_type());
            }
        }
        total += batch.num_rows();
        let ds = col_str(&batch, "datasourceId").expect("ds");
        let dt = col_str(&batch, "datatypeId").expect("dt");
        let un = col_str(&batch, "unit").expect("unit");
        let tg = col_str(&batch, "targetId").expect("targetId");
        let ti = col_str(&batch, "tissueBiosampleFromSource").expect("tissue");
        let med = batch
            .column_by_name("median")
            .and_then(|c| c.as_any().downcast_ref::<Float64Array>())
            .expect("median");
        for i in 0..batch.num_rows() {
            let key = (
                if ds.is_null(i) {
                    "<null>".into()
                } else {
                    ds.value(i).to_string()
                },
                if dt.is_null(i) {
                    "<null>".into()
                } else {
                    dt.value(i).to_string()
                },
                if un.is_null(i) {
                    "<null>".into()
                } else {
                    un.value(i).to_string()
                },
            );
            *tally.entry(key).or_default() += 1;
            if shown < 40
                && !tg.is_null(i)
                && tg.value(i) == "ENSG00000077238"
                && !dt.is_null(i)
                && dt.value(i).contains("rna")
            {
                println!(
                    "IL4R tissue={:?} median={:?} unit={:?} ds={:?}",
                    if ti.is_null(i) {
                        None
                    } else {
                        Some(ti.value(i))
                    },
                    if med.is_null(i) {
                        None
                    } else {
                        Some(med.value(i))
                    },
                    if un.is_null(i) {
                        None
                    } else {
                        Some(un.value(i))
                    },
                    if ds.is_null(i) {
                        None
                    } else {
                        Some(ds.value(i))
                    },
                );
                shown += 1;
            }
        }
    }
    println!("part 0 rows scanned: {}", total);
    for (k, v) in &tally {
        println!("  {:?} -> {}", k, v);
    }
    Ok(())
}
